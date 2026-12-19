"""Passivity-preserving DC projection of grounded RC networks."""
import json
from pathlib import Path
import numpy as np
from scipy.io import loadmat, savemat
from scipy.linalg import cho_factor, cho_solve
from . import circuit, report


def _extract(spec):
    source = dict(spec)
    if "file" in spec and Path(spec["file"]).suffix.lower()==".cir":
        path = Path(spec["file"])
        deck = path.read_text(encoding="utf-8-sig").strip().lower().splitlines()
        if len(deck)>2 and deck[1].startswith(".subckt die ") and deck[-1]==".ends die":
            # diegrid pins are held by ideal supplies, hence AC ground.
            pins = set(deck[1].split()[2:])
            lines = []
            for line in deck[2:-1]:
                tag, a, b, value = line.split()
                lines.append(" ".join([tag, "0" if a in pins else a, "0" if b in pins else b, value]))
            source = {"devices": lines}
    devices, names, _, _ = circuit._read(source)
    if not names or any(k[0] not in "rc" for k in devices):
        raise ValueError("Use a passive grounded RC circuit")
    # Physical terminals on the distributed die subcircuit use actual rail voltages.
    n = len(names)
    ports = spec["ports"]
    if not 1<=len(ports)<=8:
        raise ValueError("Use 1 to 8 port pairs")
    eye = np.eye(n)
    pin = dict(zip(names,eye))
    pin["0"] = np.zeros(n)
    g, c = np.zeros((2,n,n))
    for tag,(a,b,value) in devices.items():
        stamp = np.outer(pin[a]-pin[b], pin[a]-pin[b])
        if tag[0]=="r":
            g += stamp/value
        else:
            c += stamp*value
    if any(len(p)!=2 or p[0]==p[1] or any(k not in pin for k in p) for p in ports):
        raise ValueError("Specify valid distinct node pairs")
    b = np.column_stack([pin[i]-pin[j] for i,j in ports])
    return g,c,b


def _check(model):
    g,c,b = model
    if (g.ndim!=2 or not 1<=len(g)<=512 or g.shape!=(len(g),len(g)) or c.shape!=g.shape
            or b.ndim!=2 or b.shape[0]!=len(g) or not 1<=b.shape[1]<=8
            or any(np.iscomplexobj(a) or not np.isfinite(a).all() for a in model)):
        raise ValueError("Invalid real RC descriptor")
    if np.linalg.matrix_rank(b)!=b.shape[1]:
        raise ValueError("Use independent port pairs")
    for a in (g,c):
        if np.linalg.norm(a-a.T)>1e-10*np.linalg.norm(a):
            raise ValueError("Expected symmetric matrices")
    if np.linalg.eigvalsh(g)[0]<=0 or np.linalg.eigvalsh(c)[0]<-1e-12*np.linalg.norm(c):
        raise ValueError("Require positive definite G and positive semidefinite C")


def _project(model, moments):
    g,c,b = model
    if type(moments)!=int or not 1<=moments<=64:
        raise ValueError("Use 1 to 64 DC moments")
    factor = cho_factor(g)
    v = cho_solve(factor,b)
    q = np.empty((len(g),0))
    for _ in range(moments):
        scale = np.linalg.norm(v)
        for _ in range(2):
            v -= q@(q.T@v)
        u,s,_ = np.linalg.svd(v,full_matrices=False)
        new = u[:,s>scale*1e-12]
        if not new.size:
            break
        q = np.column_stack([q,new])
        if q.shape[1]>=len(g):
            break
        v = cho_solve(factor,c@new)
    return q.T@g@q,q.T@c@q,q.T@b


def _run(model, t, current, shunt, start):
    g,c,b = model
    a = g+(b*shunt)@b.T
    x = np.linalg.solve(a,b@current[0]) if start is None else start.copy()
    states = [x]
    dt = None
    for interval, amps in zip(np.diff(t),current[1:]):
        if dt!=interval:
            dt = interval
            factor = cho_factor(a*dt+c)
        x = cho_solve(factor,c@x+dt*(b@amps))
        states.append(x)
    states = np.array(states)
    return states@b,states


def solve(spec,out=None):
    path = Path(spec["file"]) if "file" in spec else None
    imported = path is not None and path.suffix.lower() in (".json",".mat")
    full = None
    if imported:
        if any(k in spec for k in ("devices","ports","moments")):
            raise ValueError("Imported model already defines its port order and basis")
        data = (loadmat(path,variable_names=["G","C","B","x_final"]) if path.suffix.lower()==".mat"
                else json.loads(path.read_text(encoding="utf8")))
        model = tuple(np.asarray(data[k]) for k in ("G","C","B"))
        _check(model)
        model = tuple(x.astype(float) for x in model)
    else:
        full = _extract(spec)
        _check(full)
        model = _project(full,spec["moments"])
        _check(model)
    g,c,b = model
    p = b.shape[1]
    start = None
    if spec.get("resume"):
        if not imported:
            raise ValueError("Resume requires an imported final state")
        start = np.asarray(data["x_final"]).ravel()
        if len(start)!=len(g) or np.iscomplexobj(start) or not np.isfinite(start).all():
            raise ValueError("Bad final state")
    t = np.asarray(spec["time_s"],float)
    current = np.asarray(spec["current_A"],float)
    shunt = np.asarray(spec.get("shunt_S",[0]*p),float)
    size = len(full[0]) if full else len(g)
    if (t.ndim!=1 or not 2<=len(t)<=20000 or t[0]!=0 or np.any(np.diff(t)<=0)
            or current.shape!=(len(t),p) or shunt.shape!=(p,) or np.any(shunt<0)
            or not all(np.isfinite(a).all() for a in (t,current,shunt)) or len(t)*size**3>2e9):
        raise ValueError("Check times from zero, port currents, shunts or transient size")
    y,x = _run(model,t,current,shunt,start)
    result = dict(headline=f"{len(g)} states for {p} ports", states=len(g), ports=p,
                  dc_ohm=(b.T@np.linalg.solve(g,b)).tolist(), final_V=y[-1].tolist(),
                  peak_abs_V=float(abs(y).max()), assumptions=spec,
                  warnings=["Linear RC deviations with backward Euler. Verify time steps and basis order."])
    traces = {f"port{i+1}_V":values for i,values in enumerate(y.T)}
    if full:
        original,_ = _run(full,t,current,shunt,None)
        result.update(original_states=size,max_error_V=float(abs(original-y).max()))
        traces.update({f"full{i+1}_V":values for i,values in enumerate(original.T)})
    else:
        result["warnings"].append("Imported reduced model. No full network available for error estimation.")
    if out:
        out = Path(out)
        out.mkdir(parents=True,exist_ok=True)
        matrices = dict(G=g,C=c,B=b,x_final=x[-1][:,None])
        (out/"rom.json").write_text(json.dumps({k:a.tolist() for k,a in matrices.items()},
                                               indent=2,allow_nan=False),encoding="utf8")
        savemat(out/"rom.mat",dict(**matrices,time_s=t[:,None],current_A=current,
                                   voltage_V=y,states=x,shunt_S=shunt[:,None]))
        circuit._write(out/"transient.csv",dict(time_s=t,**traces))
        report.render(out/"report.html","Reduced RC network",result,[
            dict(name="Port voltages",x=t,xunit="s",yunit="V",lines=traces)])
    return result
