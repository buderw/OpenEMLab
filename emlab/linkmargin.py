"""Statistical margin and reversible connector engineering screens."""
import csv
from pathlib import Path

import numpy as np
from scipy.special import ndtr, ndtri

from . import network, report


def _margin(main,isi,coupling,noise,target):
    # One-sided NRZ error tail with exact strongest signs, Gaussian remainder.
    taps=np.r_[isi,coupling]
    taps=taps[np.argsort(-abs(taps))]
    sigma=np.hypot(noise,np.linalg.norm(taps[8:]))
    offsets=np.zeros(1)
    for t in taps[:8]:
        offsets=np.r_[offsets+t,offsets-t]
    def tail(x):
        return np.mean(ndtr((offsets-x)/sigma))
    low,high=0.,float(max(offsets)-sigma*ndtri(target))
    for _ in range(60):
        mid=(low+high)/2
        if tail(mid)>target:
            low=mid
        else:
            high=mid
    return float(20*np.log10(main/high)),float(tail(main))


def _pulse(f,h,ui,rise):
    sp=32
    n=sp*256
    hz=np.fft.rfftfreq(n,ui/sp)
    # Preserve bulk delay when interpolating a long phase ramp.
    delay=-np.polyfit(f,np.unwrap(np.angle(h)),1)[0]/(2*np.pi)
    phase=2j*np.pi*delay
    transfer=np.interp(hz,f,h*np.exp(phase*f),right=0j)*np.exp(-phase*hz)
    excitation=np.fft.rfft(np.r_[np.ones(sp),np.zeros(n-sp)])
    spectrum=excitation*transfer*np.exp(-.5*(2*np.pi*hz*rise/2.563103)**2)
    return np.fft.irfft(spectrum,n).reshape(-1,sp)


def solve(spec,out=None):
    profile=spec["profile"]
    lanes=spec["lanes"]
    if profile not in ("NRZ","USB-C") or not 1<=len(lanes)<=16:
        raise ValueError("Expected NRZ or USB-C and 1 to 16 lanes")
    rate,noise,rise,level,ber=[float(spec[k]) for k in
        ("rate_Gbps","noise_rms_V","rise_ps","level_V","target_ber")]
    if not (0<rate<=200 and 0<noise<10 and 0<rise<=1e5 and 0<level<10 and 1e-20<=ber<.1):
        raise ValueError("Invalid rate, noise, rise time, amplitude or target")
    if profile=="USB-C" and (set(lanes)!={"normal","flipped"} or rate not in (5,10)):
        raise ValueError("Use normal and flipped lanes at 5 or 10 Gbps")
    keys=["max_il_dB","min_rl_dB","max_conversion_dB","min_margin_dB"]
    limits=spec["limits"]
    if set(limits)!=set(keys) or not all(type(v) in (int,float) and np.isfinite(v) for v in limits.values()):
        raise ValueError("Supply all four finite channel limits")
    ui=1e-9/rate
    ny=.5/ui
    checks=[]
    paths=[]
    curves={}
    warnings={"User-defined engineering limits. No USB-IF certification or IEEE COM conformance.",
              "Independent NRZ interference, eight exact taps, Gaussian remainder. No jitter, clock recovery or equalizer training."}
    for name,path in lanes.items():
        order=path["order"]
        f,s,z=network.read(path["file"],order)
        if f[0]!=0 or f[-1]<ny or len(f)<3:
            raise ValueError("Sweep must include DC and reach Nyquist")
        if f[-1]<5*ny or max(np.diff(f))*ui>1/128:
            warnings.add("Limited sweep bandwidth or resolution. Check delay and pulse convergence.")
        m=network.T@s@network.T.T
        ag=path.get("aggressors",[])
        if len(ag)>12:
            raise ValueError("At most twelve aggressor source pairs")
        for reverse in (False,True):
            i,j=(0,1) if reverse else (1,0)
            label=name+(" reverse" if reverse else " forward")
            xt=[]
            seen=set(order)
            for pair in ag:
                if len(pair)!=2 or set(pair)&seen:
                    raise ValueError("Use disjoint aggressor pairs")
                seen.update(pair)
                _,a,_=network.read(path["file"],list(pair)+order[2*i:2*i+2])
                xt.append(_pulse(f,(network.T@a@network.T.T)[:,1,0],ui,rise*1e-12)*level)
            pulse=_pulse(f,m[:,i,j],ui,rise*1e-12)*level
            margins=[]
            for phase in range(pulse.shape[1]):
                taps=pulse[:,phase]
                k=int(taps.argmax())
                coupling=np.concatenate([a[:,phase] for a in xt]) if xt else np.empty(0)
                if taps[k]<=0:
                    continue
                isi=np.delete(taps,k)
                score,error=_margin(taps[k],isi,coupling,noise,ber)
                margins.append((score,phase,error,float(taps[k]),float(np.linalg.norm(coupling))))
            if not margins:
                raise ValueError("No positive cursor")
            score,phase,error,signal,xtalk=max(margins)
            # Use measured samples through Nyquist plus its interpolated endpoint.
            def band(trace):
                return np.r_[trace[f<ny],np.interp(ny,f,trace)]
            il=float(-np.interp(ny,f,network.db(m[:,i,j])))
            rl=float(-max(band(network.db(m[:,j,j]))))
            conversion=float(max(band(network.db(m[:,i+2,j]))))
            paths.append(dict(path=label,phase_UI=phase/32,margin_dB=score,estimated_ber=error,
                              cursor_V=signal,crosstalk_rms_V=xtalk,reference_ohm=2*z))
            for key,value in zip(keys,[il,rl,conversion,score]):
                slack=(limits[key]-value)*(1 if key.startswith("max") else -1)
                checks.append(dict(path=label,metric=key,value=value,limit=limits[key],slack_dB=slack))
            curves[label]=dict(name=label,x=f/1e9,xunit="GHz",yunit="dB",
                               lines={"Through":network.db(m[:,i,j]),"Reflection":network.db(m[:,j,j]),
                                      "Mode conversion":network.db(m[:,i+2,j])})
    worst=min(v["margin_dB"] for v in paths)
    result=dict(headline=f"{worst:.3g} dB minimum statistical margin",min_margin_dB=worst,
                violations=sum(v["slack_dB"]<0 for v in checks),paths=paths,checks=checks,
                assumptions=spec,warnings=sorted(warnings))
    if out:
        root=Path(out)
        root.mkdir(parents=True,exist_ok=True)
        with (root/"checks.csv").open("w",encoding="utf8",newline="") as stream:
            writer=csv.DictWriter(stream,fieldnames=list(checks[0]))
            writer.writeheader()
            writer.writerows(checks)
        report.render(root/"report.html","Link margin - "+profile,result,list(curves.values()))
    return result
