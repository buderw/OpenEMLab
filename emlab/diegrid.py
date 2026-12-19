"""Distributed two-rail die RC mesh with multiple bumps and cell current waveforms."""
import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import splu
from .dc import _positive
from . import report


def solve(spec,out=None):
    nx,ny = spec["cells"]
    n = nx*ny
    if any(type(x)!=int or x<1 for x in (nx,ny)) or n>10000:
        raise ValueError("Use 1..10000 cells")
    def idx(xy):
        x,y = xy
        if type(x)!=int or type(y)!=int or not (0<=x<nx and 0<=y<ny):
            raise ValueError("Invalid cell coordinate")
        return x+nx*y

    t = np.asarray(spec["time_ps"],float)
    if (t.ndim!=1 or not 2<=len(t)<=20000 or not np.isfinite(t).all() or t[0]!=0
            or np.any(np.diff(t)<=0) or len(t)*n>3000000):
        raise ValueError("Use increasing picosecond times from zero within the study budget")
    supply = _positive(spec["supply_V"],"supply")
    cap = _positive(spec["cell_pF"],"capacitance")*1e-12
    # Unknowns are positive-rail droop and return-rail rise relative to ideal supply pins.
    rows,cols,values = [],[],[]
    lines = ["* Die interconnect model, one external pin per bump in input order"]
    bumps = spec["bumps"]
    if {x["rail"] for x in bumps}!={"power","return"} or len(bumps)>256:
        raise ValueError("Use both rail types and at most 256 bumps")
    lines.append(".subckt die "+" ".join(f"p{i}" for i in range(len(bumps))))
    def resistor(i,j,r):
        g = 1/r
        rows.extend([i,j,i,j])
        cols.extend([i,j,j,i])
        values.extend([g,g,-g,-g])
        lines.append(f"R{i}_{j} n{i} n{j} {r:.16g}")

    for offset,key in [(0,"power"),(n,"return")]:
        rx,ry = [_positive(v,"segment resistance") for v in spec[key+"_xy_ohm"]]
        for i in range(n):
            if i%nx+1<nx:
                resistor(offset+i,offset+i+1,rx)
            if i+nx<n:
                resistor(offset+i,offset+i+nx,ry)
    terminals = []
    for j,b in enumerate(bumps):
        i = idx(b["cell"])+(0 if b["rail"]=="power" else n)
        r = _positive(b["r_ohm"],"bump resistance")
        rows.append(i)
        cols.append(i)
        values.append(1/r)
        terminals.append((i,r))
        lines.append(f"RB{j} p{j} n{i} {r:.16g}")
    G = coo_matrix((values,(rows,cols)),shape=(2*n,2*n)).tocsc()
    E = diags([np.ones(n),np.ones(n)],[0,n],shape=(n,2*n),format="csc")
    C = cap*(E.T@E)
    current = np.zeros((len(t),n))
    probes = {}
    for load in spec["loads"]:
        i = idx(load["cell"])
        amps = np.asarray(load["current_A"],float)
        if amps.shape!=t.shape or np.any(amps<0) or not np.isfinite(amps).all():
            raise ValueError("Provide one nonnegative current per time")
        if load["name"] in probes:
            raise ValueError("Duplicate load")
        probes[load["name"]] = i
        current[:,i] += amps
    if not probes:
        raise ValueError("At least one load required")
    for i in range(n):
        lines.append(f"C{i} n{i} n{i+n} {cap:.16g}")
    lines.append(".ends die")
    # Separate waveform deck so the passive subcircuit can also be used independently.
    deck = ["* Driven die transient"]
    for j,b in enumerate(bumps):
        voltage = supply if b["rail"]=="power" else 0
        deck.append(f"V{j} p{j} 0 {voltage:.16g}")
    deck.append("XD "+" ".join(f"p{i}" for i in range(len(bumps)))+" driven")
    # Place loads inside a second, driven definition for portable access to internal nodes.
    driven = lines[:-1].copy()
    driven[1] = driven[1].replace(".subckt die ",".subckt driven ")
    for i in np.flatnonzero(current.any(axis=0)):
        driven.append(f"I{i} n{i} n{i+n} PWL(")
        driven.extend(f"+ {a:.16g}p {v:.16g}" for a,v in zip(t,current[:,i]))
        driven.append("+ )")
    deck.extend(driven+[".ends driven",f".tran {min(np.diff(t)):.16g}p {t[-1]:.16g}p",".end"])
    traces = np.empty_like(current)
    bump_currents = []
    residual = 0.
    last = None
    for j,amps in enumerate(current):
        rhs = E.T@amps
        dt = (t[j]-t[j-1])*1e-12 if j else 0.
        if dt!=last:
            A = (G+C/dt).tocsc() if j else G
            lu = splu(A)
            last = dt
        if j:
            rhs += C@state/dt
        state = lu.solve(rhs)
        traces[j] = supply-E@state
        bump_currents.append([float(state[i]/r) for i,r in terminals])
        residual = max(residual,float(abs(A@state-rhs).max()))
    if not np.isfinite(traces).all():
        raise ValueError("Nonfinite grid solution")
    j,i = np.unravel_index(traces.argmin(),traces.shape)
    vals = {name:traces[:,cell].tolist() for name,cell in probes.items()}
    warnings = ["Ideal external sources, DC initial condition and backward Euler on input samples."]
    if traces.min()<=0:
        warnings.append("Voltage collapse under imposed current. Check load assumptions.")
    result = dict(headline=f"{traces.min():.5f} V minimum",min_V=float(traces.min()),
                  worst_cell=[int(i%nx),int(i//nx)],worst_ps=float(t[j]),max_residual_A=residual,
                  minimum_map_V=traces.min(axis=0).reshape(ny,nx).tolist(),time_ps=t.tolist(),
                  load_V=vals,bump_A=bump_currents,warnings=warnings)
    if out:
        (out/"die.cir").write_text("\n".join(lines)+"\n",encoding="ascii")
        (out/"driven.cir").write_text("\n".join(deck)+"\n",encoding="ascii")
        report.render(out/"report.html","Distributed die power",result,[
            dict(name="Local rail voltage",x=t.tolist(),xunit="ps",yunit="V",lines=vals),
            dict(name="Bump currents",x=t.tolist(),xunit="ps",yunit="A",
                 lines={f"p{k} {b['rail']}":[row[k] for row in bump_currents] for k,b in enumerate(bumps)})])
    return result
