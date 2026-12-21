"""Compare a physical VNA hook-up with selected terminals of a larger model."""
import argparse
import csv
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
import skrf as rf

from emlab import acceptance as si,report


def reduce_ports(s,ports,loads):
    """Terminate unobserved ports with specified passive reflection coefficients."""
    s=np.asarray(s,complex)
    if (s.ndim!=3 or s.shape[1]!=s.shape[2] or not np.isfinite(s).all() or not ports
            or len(set(ports))!=len(ports) or set(ports)&set(loads)
            or set(ports)|set(loads)!=set(range(s.shape[1]))):
        raise ValueError("Require unique observed ports and complete disjoint loads")
    selected=s[:,ports][:,:,ports]
    active=[i for i,g in loads.items() if g!=0]
    if not active:
        return selected
    g=np.asarray([loads[i] for i in active],complex)
    if not np.isfinite(g).all() or (abs(g)>1).any():
        raise ValueError("Invalid passive load")
    loop=np.eye(len(g))-s[:,active][:,:,active]*g
    if (np.linalg.cond(loop)>1e12).any():
        raise ValueError("Ill-conditioned terminated network")
    return selected+(s[:,ports][:,:,active]*g)@np.linalg.solve(loop,s[:,active][:,:,ports])


def load_gamma(load):
    if load=="open":
        return 1.
    if load=="short":
        return -1.
    if type(load) not in (int,float) or not np.isfinite(load) or load<0:
        raise ValueError("Specify a nonnegative resistance, open or short")
    return (load-50)/(load+50)


def read_reference(path):
    if path.suffix.lower()==".csv":
        with path.open(encoding="utf-8-sig") as stream:
            rows=list(csv.DictReader(stream))
        f=np.array([float(x["Freq (MHz)"]) for x in rows])*1e6
        r=np.array([complex(float(x["re(S11)"]),float(x["im(S11)"])) for x in rows])
        z=np.array([complex(float(x["re(Z)"]),float(x["im(Z)"])) for x in rows])
        if not np.allclose((z-50)/(z+50),r,atol=3e-5,rtol=0):
            raise ValueError("Inconsistent 50 ohm reflection and impedance")
        return f,r[:,None,None]
    n=rf.Network(str(path))
    if not np.all(n.z0==50):
        raise ValueError("Require 50 ohm measurements")
    return n.f,n.s


def compare(spec,out):
    paths=[Path(spec[k]) for k in ("simulation","measurement")]
    hashes=[sha256(p.read_bytes()).hexdigest() for p in paths]
    if hashes[0]==hashes[1]:
        raise ValueError("Identical simulation and reference")
    n=rf.Network(str(paths[0]))
    f,r=read_reference(paths[1])
    if not np.all(n.z0==50):
        raise ValueError("Require 50 ohm simulation")
    si.grid(f,r[:,0,0])
    si.grid(n.f,n.s[:,0,0])
    def index(port):
        if type(port)==int and 1<=port<=n.nports:
            return port-1
        if isinstance(port,str) and n.port_names and n.port_names.count(port)==1:
            return n.port_names.index(port)
        raise ValueError(f"Unknown or ambiguous port {port}")
    ports=[index(p) for p in spec["ports"]]
    if len(ports)!=r.shape[1]:
        raise ValueError("List simulation ports in VNA order, one per measured terminal")
    unused=set(range(n.nports))-set(ports)
    loads={}
    for port,value in spec.get("loads",{}).items():
        k=index(int(port) if port.isdecimal() else port)
        if k in loads or k not in unused:
            raise ValueError("Duplicate load or load on measured port")
        loads[k]=load_gamma(value)
    for k in unused-loads.keys():
        loads[k]=load_gamma(spec["default_load"])
    m=reduce_ports(n.s,ports,loads)
    ix=np.searchsorted(f,n.f)
    if (ix>=len(f)).any() or not np.array_equal(f[ix],n.f):
        raise ValueError("VNA sweep must include every simulation frequency exactly")
    r=r[ix]
    checks=[]
    charts=[]
    values={"frequency_Hz":n.f}
    for label,s in [("reduced model",m),("VNA",r)]:
        for row in si.integrity(n.f,s):
            checks.append(dict(row,metric=label+" "+row["metric"]))
    terms=spec["terms"]
    if not terms:
        raise ValueError("Choose at least one observed path")
    def vector(p):
        ids=[p] if type(p)==int else p
        if (not isinstance(ids,list) or len(ids) not in (1,2) or
                any(type(i)!=int or not 1<=i<=len(ports) for i in ids) or len(set(ids))!=len(ids)):
            raise ValueError("Use a VNA terminal or a positive and negative pair")
        v=np.zeros(len(ports))
        v[np.array(ids)-1]=[1] if len(ids)==1 else [1,-1]
        return v/np.linalg.norm(v)
    for label,item in terms.items():
        tx,rx=map(vector,(item["drive"],item["receive"]))
        a,b=[rx@s@tx for s in (m,r)]
        si.grid(n.f,a,b)
        kind=item["kind"]
        if kind=="reflection" and np.array_equal(tx,rx):
            checks+=si.reflection(n.f,a,b,label)
        elif kind=="through" and not (tx*rx).any():
            checks+=si.transmission(n.f,a,b,label,item.get("floor_db"))
        elif kind=="coupling" and not (tx*rx).any():
            floor=float(item["floor_db"])
            if not np.isfinite(floor) or floor>=0:
                raise ValueError("Specify a negative calibrated noise floor in dB")
            use=abs(b)>=10**((floor+10)/20)
            checks.append(si.check(label+" excluded samples",int(sum(~use)),0))
            if use.sum()>=3:
                db=abs(20*np.log10(np.maximum(abs(a[use]),1e-15)/abs(b[use])))
                checks.extend([si.check(label+" p95 dB",np.percentile(db,95),3),
                               si.peak(label+" peak dB",db,6,n.f[use])])
            else:
                raise ValueError("Insufficient coupling samples above the noise floor")
        else:
            raise ValueError("Check path type and terminal selection")
        for name,x in [("model",a),("VNA",b)]:
            values[label+"_"+name+"_real"]=x.real
            values[label+"_"+name+"_imag"]=x.imag
        charts.append(dict(name=label,x=n.f/1e9,xunit="GHz",yunit="dB",
                           lines={k:20*np.log10(np.maximum(abs(x),1e-15)) for k,x in [("Model",a),("VNA",b)]}))
        charts.append(dict(name=label+" complex difference",x=n.f/1e9,xunit="GHz",
                           yunit="linear",lines={"Absolute error":abs(a-b)}))
    result=dict(inputs=spec,sha256=hashes,samples=len(ix),source_samples=len(f),
                loaded_ports=len(loads),checks=checks,
                warnings=["Diagnostic only. Confirm fixtures, reference planes and unused port loads.",
                          "No alignment or interpolation. Scores cover simulation frequencies only."])
    out.mkdir(exist_ok=True,parents=True)
    with (out/"comparison.csv").open("w",newline="") as stream:
        writer=csv.writer(stream)
        writer.writerow(values)
        writer.writerows(zip(*values.values()))
    title="VNA port comparison"
    if spec.get("synthetic"):
        title="Synthetic port check · no measured hardware"
        result["warnings"].insert(0,"Reference generated from the simulation. No hardware accuracy claim.")
    (out/"summary.json").write_text(json.dumps(result,indent=2,allow_nan=False))
    report.render(out/"report.html",title,result,charts,
                  acceptance=[dict(c,comparison="SI-1",passed=c["status"]=="PASS") for c in checks])
    return result


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("spec",type=Path)
    parser.add_argument("--out",type=Path,default=Path("runs/vna_ports"))
    args=parser.parse_args()
    result=compare(json.loads(args.spec.read_text()),args.out)
    print(result["checks"])
