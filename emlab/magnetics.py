"""Voltage-driven two-winding transformer with a reversible piecewise-linear core."""
from pathlib import Path
import numpy as np
from . import report

MU=4e-7*np.pi


def solve(spec,out=None):
    def number(key,allow_zero=False):
        x=spec[key]
        if type(x) not in (int,float) or not np.isfinite(x) or x<0 or (not allow_zero and x==0):
            raise ValueError("Invalid "+key)
        return x

    p,s=number("primary_turns"),number("secondary_turns")
    if type(p)!=int or type(s)!=int:
        raise ValueError("Require integer turns.")
    area=number("area_mm2")*1e-6
    length=number("path_mm")*.001
    gap=number("gap_mm",True)*.001
    load=number("load_ohm")
    rp=number("primary_ohm",True)
    rs=number("secondary_ohm",True)
    table=np.array(spec["BH_T_A_per_m"],float)
    drive=np.array(spec["drive_us_V"],float)
    for a in (table,drive):
        if a.ndim!=2 or a.shape[1]!=2 or not 2<=len(a)<=4096 or not np.isfinite(a).all():
            raise ValueError("Use 2 to 4096 finite pairs per table.")
    if np.any(table[0]!=0) or np.any(np.diff(table,axis=0)<=0):
        raise ValueError("B and H must increase strictly from zero.")
    dt=drive[:,0]*1e-6
    volts=drive[:,1]
    if np.any(dt<=0) or not np.any(volts):
        raise ValueError("Use positive durations and a nonzero voltage.")
    flux=np.r_[0,np.cumsum(volts*dt)/(area*p)]
    if abs(flux[-1])>1e-10*np.ptp(flux):
        raise ValueError("Periodic operation requires balanced volt-seconds.")
    bias=spec.get("center_T",0)
    if type(bias) not in (float,int) or not np.isfinite(bias):
        raise ValueError("Expected finite center_T.")
    flux+=bias-(flux.min()+flux.max())/2
    b,h=table.T
    peak=float(max(abs(flux)))
    if peak>b[-1]:
        raise ValueError("Flux exceeds supplied B-H curve.")
    # Split at every change in differential permeability. Current is affine
    # within each interval so both mean power and RMS integrate exactly.
    knots=np.r_[-b[:0:-1],b]
    timeline=[0.]
    field=[flux[0]]
    forcing=[]
    for t,v,start,end in zip(dt,volts,flux,flux[1:]):
        inside=knots[(knots>min(start,end))&(knots<max(start,end))]
        if end<start:
            inside=inside[::-1]
        if len(field)+len(inside)>100000:
            raise ValueError("Reduce the number of drive or B-H intervals.")
        origin=timeline[-1]
        for k in inside:
            timeline.append(origin+t*(k-start)/(end-start))
            field.append(k)
        timeline.append(origin+t)
        field.append(end)
        forcing.extend([v]*(1+len(inside)))
    field=np.asarray(field)
    im=(length*np.interp(abs(field),b,h)*np.sign(field)+gap*field/MU)/p
    v=np.asarray(forcing)
    sec=v*s/p/(load+rs)
    i0,i1=im[:-1]+sec*s/p,im[1:]+sec*s/p
    weights=np.diff(timeline)/timeline[-1]
    ip2=weights@((i0*i0+i0*i1+i1*i1)/3)
    is2=weights@(sec**2)
    copper=ip2*rp+is2*rs
    power=is2*load
    # Incremental tangent around the specified bias for a linear SPICE model.
    idx=min(len(b)-2,np.searchsorted(b,abs(bias),side="right")-1)
    reluctance=(length*np.diff(h)[idx]/np.diff(b)[idx]+gap/MU)/area
    lp,ls=p*p/reluctance,s*s/reluctance
    warnings=["Drive specifies induced primary voltage. Source supplies the additional winding drop.",
              "Reversible B-H curve. Omits hysteresis, eddy loss, leakage, capacitive effects and heating.",
              "SPICE model is linearized at center_T with ideal coupling."]
    result=dict(headline=f"{peak:.4g} T peak flux density",peak_T=peak,frequency_hz=float(1/timeline[-1]),
                primary_rms_A=float(np.sqrt(ip2)),secondary_rms_A=float(np.sqrt(is2)),
                load_W=float(power),copper_W=float(copper),input_W=float(weights@(v*(i0+i1)/2)+rp*ip2),
                primary_incremental_H=float(lp),secondary_incremental_H=float(ls),
                time_us=(np.array(timeline)*1e6).tolist(),B_T=field.tolist(),magnetizing_A=im.tolist(),
                warnings=warnings,assumptions=spec)
    if out:
        deck=["* Incremental transformer. First terminal of each pair dotted.",".subckt TX P N S R"]
        for name,resistance,pos,neg,L in [("p",rp,"P","N",lp),("s",rs,"S","R",ls)]:
            if resistance:
                deck.append(f"R{name} {pos} w{name} {resistance}")
                pos="w"+name
            deck.append(f"L{name} {pos} {neg} {L:.14g}")
        deck.extend(["Kcore Lp Ls 1",".ends TX",""])
        (Path(out)/"model.cir").write_text("\n".join(deck),encoding="ascii")
        charts=[dict(name=name,x=result["time_us"],xunit="us",yunit=unit,lines={name:values})
                for name,unit,values in [("Flux density","T",field),("Magnetizing current","A",im)]]
        report.render(Path(out)/"report.html","Transformer cycle",result,charts)
    return result
