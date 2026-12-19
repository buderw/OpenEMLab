"""Small SPICE subset solved by modified nodal analysis in SI units."""
from pathlib import Path
import csv
import re
import numpy as np
from . import report

_KT=1.380649e-23*300.15
_Q=1.602176634e-19
_VT=_KT/_Q
_IS=1e-14
_SCALE={"":1,"t":1e12,"g":1e9,"meg":1e6,"k":1e3,"m":1e-3,"u":1e-6,"n":1e-9,"p":1e-12,"f":1e-15}
_MODEL=".model dideal d(is=1e-14 n=1)"


def _value(x):
    match=re.fullmatch(r"([+-]?(?:[0-9]+[.]?[0-9]*|[.][0-9]+)(?:e[+-]?[0-9]+)?)([a-z]*)",x)
    if not match or match[2] not in _SCALE:
        raise ValueError("Expected a SPICE numeric value, received "+x)
    val=float(match[1])*_SCALE[match[2]]
    if not np.isfinite(val):
        raise ValueError("Nonfinite element value")
    return val


def _name(x):
    if not re.fullmatch("[a-z0-9_]+",x):
        raise ValueError("Use alphanumeric identifiers with optional underscores")
    return x


def _source(args):
    # Optional bias, AC magnitude and phase, then piecewise linear excitation.
    args=list(args)
    dc=None
    ac=0j
    pwl=None
    if args and args[0] not in ("ac","pwl"):
        if args[0]=="dc":
            args.pop(0)
        if not args:
            raise ValueError("Missing bias value")
        dc=_value(args.pop(0))
    if args and args[0]=="ac":
        if len(args)<2:
            raise ValueError("Missing AC magnitude")
        amplitude=_value(args[1])
        args=args[2:]
        phase=_value(args.pop(0)) if args and args[0]!="pwl" else 0.
        ac=amplitude*np.exp(1j*np.deg2rad(phase))
    if args:
        if args[0]!="pwl" or len(args)<5 or len(args)%2!=1:
            raise ValueError("Use DC value, AC magnitude [degrees], PWL(time value ...)")
        pwl=np.array([_value(t) for t in args[1:]]).reshape(-1,2)
        if pwl[0,0]!=0 or np.any(np.diff(pwl[:,0])<=0):
            raise ValueError("PWL times must increase from zero")
        if dc is not None and pwl[0,1]!=dc:
            raise ValueError("PWL first value must match bias")
        dc=float(pwl[0,1])
    return dc or 0.,ac,pwl


def _read(spec):
    if ("file" in spec)==("devices" in spec):
        raise ValueError("Provide devices or one circuit file")
    if "file" in spec:
        path=Path(spec["file"])
        if path.suffix.lower()!=".cir":
            raise ValueError("Expected a .cir file")
        deck=path.read_text(encoding="utf-8-sig").strip().splitlines()
        if len(deck)<3 or deck[-1].strip().lower()!=".end":
            raise ValueError("Include a title and final .end line")
        lines=[s for s in deck[1:-1] if s.strip() and not s.lstrip().startswith("*")]
    else:
        lines=spec["devices"]
    if not isinstance(lines,list) or not 1<=len(lines)<=256:
        raise ValueError("Use 1..256 SPICE device lines")
    nodes=set()
    devices={}
    extras=[]
    deck=["OpenEMLab circuit"]
    for line in lines:
        if not isinstance(line,str) or not line.isascii() or len(line.splitlines())!=1:
            raise ValueError("Provide one ASCII device per line")
        line=line.strip().lower()
        if line==_MODEL:
            continue
        parts=re.split(r"[\s(),]+",line.strip(" )"))
        if len(parts)<4:
            raise ValueError("Expected device, nodes and value")
        tag,a,b,*args=parts
        if a==b or _name(tag) in devices or tag[0] not in "rlcvid":
            raise ValueError("Duplicate, shorted or unsupported device "+tag)
        nodes.update((_name(a),_name(b)))
        kind=tag[0]
        if kind in "vi":
            arg=_source(args)
        elif kind=="d":
            if args!=["dideal"]:
                raise ValueError("Only the built-in dideal diode is supported")
            arg=None
        else:
            if len(args)!=1 or not _value(args[0])>0:
                raise ValueError("Expected a positive passive value")
            arg=_value(args[0])
        if kind in "vl":
            extras.append(tag)
        devices[tag]=(a,b,arg)
        deck.append(line)
    if any(key.startswith("d") for key in devices):
        deck.append(_MODEL)
    if "0" not in nodes or not devices:
        raise ValueError("Include ground node 0")
    return devices,sorted(nodes-{"0"}),extras,deck+[".end"]


def _grid(start,stop,points,log):
    if type(points)!=int or not 2<=points<=20001 or not 0<=start<stop<np.inf or (log and not start):
        raise ValueError("Check study interval and point count")
    return np.geomspace(start,stop,points) if log else np.linspace(start,stop,points)


def _write(path,columns):
    with path.open("w",newline="",encoding="utf8") as fh:
        writer=csv.writer(fh)
        writer.writerow(columns)
        writer.writerows(zip(*columns.values()))


def _stamp(spec):
    devices,nodes,extras,deck=_read(spec)
    n=len(nodes)+len(extras)
    if n>128:
        raise ValueError("Use at most 128 nodal and branch unknowns")
    basis=np.eye(n)
    pin={"0":np.zeros(n),**dict(zip(nodes,basis))}
    currents=dict(zip(extras,basis[len(nodes):]))
    pair=spec["probe"]
    if not isinstance(pair,list) or len(pair)!=2 or any(str(a).lower() not in pin for a in pair):
        raise ValueError("Choose two valid probe terminals")
    probe=pin[str(pair[0]).lower()]-pin[str(pair[1]).lower()]
    if not probe.any():
        raise ValueError("Probe terminals must differ")
    # G x + C dx/dt + diode currents = source
    g=np.zeros((n,n))
    c=np.zeros_like(g)
    bias=np.zeros(n)
    excitation=np.zeros(n,complex)
    sources=[]
    noise=[]
    diodes=[]
    for tag,(a,b,value) in devices.items():
        v=pin[a]-pin[b]
        kind=tag[0]
        if kind=="r":
            g+=np.outer(v,v)/value
            noise.append(v*np.sqrt(4*_KT/value))
        if kind=="c":
            c+=value*np.outer(v,v)
        if kind in "vl":
            i=currents[tag]
            g+=np.outer(i,v)+np.outer(v,i)
            if kind=="l":
                c-=value*np.outer(i,i)
        if kind in "vi":
            drive=currents[tag] if kind=="v" else -v
            dc,ac,pwl=value
            bias+=drive*dc
            excitation+=drive*ac
            if pwl is not None:
                sources.append((drive,dc,pwl))
        if kind=="d":
            diodes.append(v)
    d=np.array(diodes).reshape(-1,n)

    return nodes,extras,deck,probe,g,c,bias,excitation,sources,noise,d,currents,pin


def solve(spec,out=None):
    nodes,extras,deck,probe,g,c,bias,excitation,sources,noise,d,currents,_=_stamp(spec)
    n=len(bias)

    def iterate(a,rhs,x):
        for _ in range(80):
            voltage=d@x
            if np.any(voltage>2.):
                raise ValueError("Diode forward bias outside numerical range")
            ed=_IS*np.exp(voltage/_VT)
            slope=ed/_VT
            jac=a+(d.T*slope)@d
            residual=rhs-a@x-d.T@(ed-_IS)
            try:
                dx=np.linalg.solve(jac,residual)
            except np.linalg.LinAlgError as exc:
                raise ValueError("Singular circuit. Check DC paths, voltage loops and inductors.") from exc
            if not np.isfinite(dx).all():
                raise ValueError("Nonfinite circuit solution")
            if not len(d):
                return x+dx,jac,ed
            if max(abs(dx))<=1e-11*(1+max(abs(x))) and max(abs(residual))<1e-9:
                return x,jac,ed
            # Bound forward diode steps without slowing large reverse excursions.
            x=x+dx/max(1.,max(d@dx)/.1)
        raise ValueError("Diode iteration did not converge")

    x,jac,ed=iterate(g,bias,np.zeros(n))
    result=dict(dc_output_V=float(probe@x),nodes_V=dict(zip(nodes,x[:len(nodes)].tolist())),
                branch_A=dict(zip(extras,x[len(nodes):].tolist())),assumptions=spec,
                warnings=["Ideal lumped devices at 300.15 K. No package parasitics or device limits."])
    charts=[]
    tables={}
    if "ac" in spec:
        opts=spec["ac"]
        f=_grid(opts["start_hz"],opts["stop_hz"],opts["points"],True)
        if n**3*len(f)>1e9:
            raise ValueError("Reduce AC sweep size")
        noise.extend(d*np.sqrt(2*_Q*(ed+_IS))[:,None])
        generators=np.array(noise).reshape(-1,n)
        values=[]
        density=[]
        for hz in f:
            # Adjoint maps all independent source injections to one probe.
            try:
                transfer=np.linalg.solve((jac+2j*np.pi*hz*c).T,probe)
            except np.linalg.LinAlgError as exc:
                raise ValueError("Singular AC sample") from exc
            values.append(transfer@excitation)
            density.append(np.linalg.norm(generators@transfer))
        values=np.array(values)
        phase=np.angle(values,deg=True)
        result.update(noise_rms_V=float(np.sqrt(np.trapezoid(np.square(density),f))),
                      peak_ac_V=float(max(abs(values))))
        tables["sweep.csv"]=dict(frequency_Hz=f,real_V=values.real,imag_V=values.imag,
                                 magnitude_V=abs(values),phase_deg=phase,noise_V_sqrtHz=density)
        for name,unit,line in [("AC amplitude","V",abs(values)),("AC phase","deg",phase),
                               ("Output noise density","nV/sqrt(Hz)",np.array(density)*1e9)]:
            charts.append(dict(name=name,x=f,xunit="Hz",xlog=True,yunit=unit,lines={"probe":line}))
    if "transient" in spec:
        opts=spec["transient"]
        stop=opts["stop_s"]
        grid=_grid(0.,stop,opts["points"],False)
        for _,_,wave in sources:
            grid=np.union1d(grid,wave[wave[:,0]<=stop,0])
        # Decimal netlist times and arithmetic grid points may differ by an ulp.
        grid=grid[np.r_[np.diff(grid)>8*np.spacing(grid[1:]),True]]
        if len(grid)>30000 or len(grid)*n**3>1e9:
            raise ValueError("Reduce transient size")
        samples=[x]
        for t,dt in zip(grid[1:],np.diff(grid)):
            drive=bias.copy()
            for vec,dc,wave in sources:
                drive+=vec*(np.interp(t,*wave.T)-dc)
            x,_,_=iterate(g+c/dt,drive+c@x/dt,x)
            samples.append(x)
        history=np.array(samples)
        output=history@probe
        tables["transient.csv"]=dict(time_s=grid,output_V=output)
        tables["transient.csv"].update({key+"_A":history@v for key,v in currents.items()})
        result.update(peak_output_V=float(max(output)),min_output_V=float(min(output)),
                      final_output_V=float(output[-1]),time_samples=len(grid))
        result["warnings"].append("Backward Euler starts at DC bias. Refine the time grid to check damping and peak error.")
        charts.append(dict(name="Transient response",x=grid,xunit="s",yunit="V",lines={"probe":output}))
    if out is not None:
        out=Path(out)
        out.mkdir(exist_ok=True,parents=True)
        for path,columns in tables.items():
            _write(out/path,columns)
        (out/"circuit.cir").write_text("\n".join(deck)+"\n",encoding="ascii")
        report.render(out/"report.html","Circuit response",result,charts)
    return result
