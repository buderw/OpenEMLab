"""Coupled steady plate and one-way air channels, prescribed flow."""
import numpy as np
from scipy.sparse import lil_matrix
from scipy.sparse.linalg import splu
from . import report
from .dc import _positive


def solve(spec, out=None):
    nx, ny = spec["cells"]
    if any(type(i) is not int or i < 1 for i in (nx, ny)) or nx*ny > 50000:
        raise ValueError("Use 1..50000 plate cells")
    n = nx*ny
    dx, dy = [_positive(x, "pitch")*.001 for x in spec["pitch_mm"]]
    kt = _positive(spec["k_W_mK"], "conductivity")*_positive(spec["thickness_mm"], "thickness")*.001
    h = _positive(spec["h_W_m2K"], "film coefficient")*dx*dy
    cp = _positive(spec.get("cp_J_kgK",1005), "specific heat")
    flow = np.array([_positive(x, "mass flow") for x in spec["flow_g_s"]])*.001
    if len(flow) != ny:
        raise ValueError("Specify one mass flow per row")
    inlet, limit = float(spec["inlet_C"]), float(spec["limit_C"])
    if not np.isfinite([inlet,limit]).all():
        raise ValueError("Invalid temperature")
    a = lil_matrix((2*n,2*n))
    # Temperatures are rises over inlet. Each air cell discharges at its bulk temperature.
    for i in range(n):
        y, x = divmod(i,nx)
        for j, g in [(i+1,kt*dy/dx if x+1<nx else 0),
                     (i+nx,kt*dx/dy if y+1<ny else 0),(i+n,h)]:
            if g:
                a[i,i] += g
                a[j,j] += g
                a[i,j] -= g
                a[j,i] -= g
        a[i+n,i+n] += cp*flow[y]
        if x:
            a[i+n,i+n-1] -= cp*flow[y]
    lu = splu(a.tocsc())

    def index(cell):
        x,y = cell
        if type(x) is not int or type(y) is not int or not (0<=x<nx and 0<=y<ny):
            raise ValueError("Heater outside plate")
        return y*nx+x

    rhs = np.zeros(2*n)
    for heater in spec["heaters"]:
        rhs[index(heater["cell"])] += _positive(heater["W"], "power")
    options = spec.get("move")
    candidates = options["cells"] if options else [None]
    if not 1 <= len(candidates) <= 512:
        raise ValueError("Use 1..512 candidates")
    trials, best = [], None
    for cell in candidates:
        b = rhs.copy()
        if options:
            b[index(cell)] += _positive(options["W"], "movable power")
        t = inlet + lu.solve(b)
        peak = float(t[:n].max())
        trials.append(dict(cell=cell, peak_C=peak, passes=peak<=limit))
        if best is None or peak < best[0]:
            best = peak, cell, t, b.sum()
    peak, cell, t, power = best
    solid, air = t.reshape(2,ny,nx)
    outlet = air[:,-1]
    hot = outlet > limit
    result = dict(headline=f"{peak:.2f} C peak plate", peak_C=peak, selected_cell=cell,
                  candidates=trials, plate_C=solid.tolist(), air_C=air.tolist(),
                  outlet_above_limit_g_s=float(1000*flow[hot].sum()),
                  outlet_at_or_below_limit_g_s=float(1000*flow[~hot].sum()),
                  plate_above_limit_mm2=float(np.sum(solid>limit)*dx*dy*1e6),
                  balance_error_W=float(power-cp*flow@(outlet-inlet)),
                  warnings=["Prescribed independent air streams and film coefficient. Insulated plate edges."])
    if out:
        report.render(out/"report.html","Enclosure cooling",result,[
            dict(name=name,x=((np.arange(nx)+.5)*dx*1000).tolist(),xunit="mm",yunit="C",
                 lines={f"Row {i}":row.tolist() for i,row in enumerate(data)})
            for name,data in [("Plate",solid),("Air",air)]])
    return result
