"""Independent differential channel correlation across unlike Touchstone grids."""
import csv
from hashlib import sha256
from pathlib import Path
import numpy as np

from . import network, report

_METRICS = {"SDD21", "SDD11", "SDD22", "SCD21", "insertion_dB", "phase_deg", "delay_ps"}


def _number(x):
    if type(x) not in (int,float) or not np.isfinite(x) or x < 0:
        raise ValueError("Expected finite nonnegative settings.")
    return x


def _load(item,band,z0,delay,digests):
    path=Path(item["file"])
    if path not in digests:
        with path.open("rb") as stream:
            digest=sha256()
            for block in iter(lambda:stream.read(1<<20),b""):
                digest.update(block)
        digests[path]=digest.hexdigest()
    f,s,_,info=network.read_info(path,item["order"],z0)
    lo,hi=band
    if f[0]>lo or f[-1]<hi:
        raise ValueError("Both files must cover the entire acceptance band.")
    use=slice(f.searchsorted(lo,"right")-1,f.searchsorted(hi)+1)
    f=f[use]
    if len(f)<3:
        raise ValueError("Need at least three bracketing samples per input.")
    m=network.T@s[use]@network.T.T
    terms=dict(SDD21=m[:,1,0],SDD11=m[:,0,0],SDD22=m[:,1,1],SCD21=m[:,3,0])
    # A specified delay bound is needed because wrapped data alone cannot reveal aliasing.
    if np.max(np.diff(f))*delay*1e-12>=.5:
        raise ValueError("Sweep spacing aliases the supplied maximum delay. Use finer samples.")
    if np.min(abs(terms["SDD21"]))<.001:
        raise ValueError("Transmission below -60 dB. Narrow the band to avoid unreliable phase.")
    phase=np.unwrap(np.angle(terms["SDD21"]))
    slope=-np.diff(phase)/np.diff(f)*1e12/(2*np.pi)
    if np.max(abs(slope))>delay*(1+1e-9):
        raise ValueError("Observed interval delay exceeds max_delay_ps.")
    meta=dict(sha256=digests[path],touchstone=info,bracketing_samples=len(f),
              max_spacing_hz=float(np.diff(f).max()))
    return f,terms,phase,slope,meta


def _resample(data,grid):
    f,terms,phase,slope,_=data
    vals={k:np.interp(grid,f,v) for k,v in terms.items() if k!="SDD21"}
    vals["SDD21"]=np.interp(grid,f,abs(terms["SDD21"]))*np.exp(1j*np.interp(grid,f,phase))
    # Each common interval lies wholly within a single native interval.
    delays=slope[np.searchsorted(f,grid[:-1],side="right")-1]
    return vals,delays


def _compare(case,band,z0,delay,digests,limits):
    a,b=[_load(case[key],band,z0,delay,digests) for key in ("reference","simulation")]
    if a[-1]["sha256"]==b[-1]["sha256"]:
        raise ValueError("Reference and simulation must be different files by content.")
    native=np.union1d(a[0],b[0])
    grid=np.r_[band[0],native[(native>band[0])&(native<band[1])],band[1]]
    x,dx=_resample(a,grid)
    y,dy=_resample(b,grid)
    ts=x["SDD21"]
    us=y["SDD21"]
    errors={key:abs(y[key]-v) for key,v in x.items()}
    errors.update(insertion_dB=network.db(ts)-network.db(us),
                  phase_deg=np.angle(us*ts.conj(),deg=True),delay_ps=dy-dx)
    scores={}
    for key,values in errors.items():
        i=int(abs(values).argmax())
        location=grid[i] if key!="delay_ps" else (grid[i]+grid[i+1])/2
        peak=float(abs(values[i]))
        if key=="delay_ps":
            rms=float(np.sqrt(np.average(values**2,weights=np.diff(grid))))
        else:
            rms=float(np.sqrt(np.trapezoid(values**2,grid)/(grid[-1]-grid[0])))
        scores[key]=dict(peak=peak,worst_hz=float(location),rms=rms,
                         slack=limits[key]-peak,passed=peak<=limits[key])
    result=dict(reference=a[-1],simulation=b[-1],samples=len(grid),scores=scores,
                passed=all(r["passed"] for r in scores.values()))
    columns={"frequency_hz":grid}
    for label,terms in (("reference",x),("simulation",y)):
        for name,v in terms.items():
            columns[label+"_"+name+"_real"]=v.real
            columns[label+"_"+name+"_imag"]=v.imag
    columns.update({"error_"+key:values for key,values in errors.items()})
    columns.update(delay_stop_hz=grid[1:],reference_delay_ps=dx,simulation_delay_ps=dy)
    return result,columns


def solve(spec,out=None):
    lo,hi=map(_number,spec["band_hz"])
    delay=_number(spec["max_delay_ps"])
    if hi<=lo or not delay:
        raise ValueError("Use an increasing band and a positive delay bound.")
    limits=spec["limits"]
    if set(limits)!=_METRICS:
        raise ValueError("Supply all seven peak limits.")
    for value in limits.values():
        _number(value)
    cases=spec["cases"]
    if not 1<=len(cases)<=32:
        raise ValueError("Specify one to 32 cases.")
    results={}
    seen={}
    digests={}
    charts=[]
    tables=[]
    checks=[]
    metadata=("name","coupon","model_revision","reference_planes","stackup","source")
    for case in cases:
        role=case["role"]
        if role not in ("development","holdout") or case["kind"] not in ("synthetic","measurement"):
            raise ValueError("Specify role and reference kind.")
        if any(not isinstance(case[k],str) or not case[k].strip() for k in metadata):
            raise ValueError("Supply complete case provenance.")
        name=case["name"]
        if name in results or not name.isprintable() or name.lstrip().startswith(("=","+","-","@")):
            raise ValueError("Use unique plain case names.")
        r,columns=_compare(case,[lo,hi],spec.get("z0_ohm",50),delay,digests,limits)
        for identity in ("coupon:"+case["coupon"].strip().casefold(),"file:"+r["reference"]["sha256"]):
            if seen.setdefault(identity,role)!=role:
                raise ValueError("Holdout coupon and reference file must be separate from development.")
        results[name]=dict(r,role=role,kind=case["kind"])
        tables.append((name,role,columns))
        f=columns["frequency_hz"]*1e-9
        for metric,score in r["scores"].items():
            checks.append(dict(comparison=name+" / "+role,metric=metric,value=score["peak"],
                               limit=limits[metric],passed=score["passed"]))
        for term in ("SDD21","SDD11","SDD22","SCD21"):
            curves={}
            for label in ("reference","simulation"):
                prefix=label+"_"+term
                curves[label.title()]=network.db(columns[prefix+"_real"]+1j*columns[prefix+"_imag"])
            charts.append(dict(name=name+" / "+term,x=f,xunit="GHz",yunit="dB",lines=curves))
        charts.append(dict(name=name+" / Group delay",x=(f[:-1]+f[1:])/2,xunit="GHz",yunit="ps",
                           lines={key.title():columns[key+"_delay_ps"] for key in ("reference","simulation")}))
        for key,unit in (("insertion_dB","dB"),("phase_deg","deg"),("delay_ps","ps"),
                         ("SDD11","linear"),("SDD21","linear"),("SDD22","linear"),("SCD21","linear")):
            points=(f[1:]+f[:-1])/2 if key=="delay_ps" else f
            lines={"Error":columns["error_"+key],"Limit":np.full(len(points),limits[key])}
            if key.endswith(("_ps","_dB","_deg")):
                lines["Lower"]=-lines["Limit"]
            charts.append(dict(name=name+" / Error in "+key,x=points,xunit="GHz",yunit=unit,lines=lines))
    held=[r for r in results.values() if r["role"]=="holdout"]
    if not held:
        raise ValueError("Include at least one holdout.")
    passed=sum(r["passed"] for r in held)
    measured=sum(r["kind"]=="measurement" for r in held)
    warnings=["Roles, source, stack and reference planes are caller declarations. Verify calibration, polarity and independence.",
              "Piecewise interpolation cannot resolve unsampled features. No fitted delay or attenuation offsets."]
    if measured<len(held):
        warnings.append("Synthetic holdouts exercise software only and cannot establish hardware correlation.")
    result=dict(headline=f"{passed} of {len(held)} holdouts within limits",holdouts=len(held),
                measured_holdouts=measured,holdouts_passed=passed,within_targets=passed==len(held),
                cases=results,warnings=warnings,assumptions=spec)
    if out:
        folder=Path(out)
        folder.mkdir(parents=True,exist_ok=True)
        with (folder/"correlation.csv").open("w",encoding="utf8",newline="") as stream:
            writer=csv.writer(stream)
            writer.writerow(["case","role",*tables[0][2]])
            for name,role,columns in tables:
                for i in range(len(columns["frequency_hz"])):
                    writer.writerow([name,role,*[a[i] if i<len(a) else "" for a in columns.values()]])
        report.render(folder/"report.html","Channel correlation",result,charts,acceptance=checks)
    return result
