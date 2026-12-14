"""Low-pass circuit and digital prototypes with a separate impedance matching network."""
from pathlib import Path
import csv
import json
import numpy as np
from scipy import signal

from .materials import _number
from .network import db
from . import report


def _ladder(parts,f,rs,rl):
    # Cascaded ABCD blocks, normalized to available source power.
    a,d=np.ones((2,len(f)),complex)
    b,c=np.zeros((2,len(f)),complex)
    for part in parts:
        y=2j*np.pi*f
        if part["kind"]=="L":
            z=y*part["value"]
        else:
            z=1/(y*part["value"])
        if part["series"]:
            b,d=a*z+b,c*z+d
        else:
            a,c=a+b/z,c+d/z
    denom=a+b/rl+rs*(c+d/rl)
    return 2*np.sqrt(rs/rl)/denom,(a+b/rl-rs*(c+d/rl))/denom


def _deck(parts,rs,rl):
    # Source amplitude 2 gives a unit normalized low-frequency transfer for equal terminations.
    deck=["OpenEMLab terminated ladder","V1 src 0 DC 0 AC 2",f"Rs src n0 {rs:.17g}"]
    node=0
    for i,part in enumerate(parts,1):
        target=f"n{node+1}" if part["series"] else "0"
        deck.append(f'{part["kind"]}{i} n{node} {target} {part["value"]:.17g}')
        node+=int(part["series"])
    deck.extend([f"Rl n{node} 0 {rl:.17g}",".end"])
    return deck


def _lc(order,omega,r):
    g=2*np.sin(np.pi*(2*np.arange(order)+1)/(2*order))
    return [dict(kind="L",series=True,value=float(k*r/omega)) if i%2==0 else
            dict(kind="C",series=False,value=float(k/(r*omega))) for i,k in enumerate(g)]


def _match(omega,rs,rl,topology):
    if topology not in ("lowpass","highpass"):
        raise ValueError("Use lowpass or highpass matching.")
    if rs==rl:
        return []
    small,large=sorted((rs,rl))
    q=np.sqrt(large/small-1)
    if topology=="lowpass":
        parts=[dict(kind="L",series=True,value=float(small*q/omega)),
               dict(kind="C",series=False,value=float(q/(large*omega)))]
    else:
        parts=[dict(kind="C",series=True,value=float(1/(omega*small*q))),
               dict(kind="L",series=False,value=float(large/(omega*q)))]
    return parts if rs<rl else parts[::-1]


def _active(order,omega,r,gbw,f):
    # Equal-R Sallen-Key stages with unity followers. Solve KCL using
    # frequency-dependent closed-loop follower gain, including feedback current.
    s=2j*np.pi*f
    gain=1e5
    tau=gain/(2*np.pi*gbw)
    follower=gain/(1+gain+s*tau)
    deck=["OpenEMLab low-pass with finite-bandwidth followers","V1 in 0 AC 1"]
    stages=[]
    h=np.ones_like(s)
    source="in"
    q=sorted(.5/np.sin(np.pi*(2*i+1)/(2*order)) for i in range(order//2))
    for i,quality in enumerate(([None] if order%2 else [])+q,1):
        output=f"out{i}"
        if quality is None:
            cg=1/(omega*r)
            h*=follower/(1+s*r*cg)
            deck.append(f"R{i}a {source} p{i} {r:.17g}")
            stages.append(dict(r_ohm=r,ground_f=cg))
        else:
            cg=1/(2*quality*r*omega)
            cf=2*quality/(r*omega)
            h*=follower/(1+2*s*r*cg+s*r*cf*(1-follower)+(s*r)**2*cg*cf)
            deck.extend([f"R{i}a {source} m{i} {r:.17g}",f"R{i}b m{i} p{i} {r:.17g}",
                         f"C{i}f m{i} {output} {cf:.17g}"])
            stages.append(dict(q=float(quality),r_ohm=r,ground_f=float(cg),feedback_f=float(cf)))
        deck.extend([f"C{i}g p{i} 0 {cg:.17g}",f"E{i}a amp{i} 0 p{i} {output} {gain:.17g}",
                     f"R{i}p amp{i} pole{i} 1",f"C{i}p pole{i} 0 {tau:.17g}",
                     f"E{i}b {output} 0 pole{i} 0 1"])
        source=output
    deck.append(".end")
    return stages,h,deck


def _switched(fc,fs,hold,f):
    # Each period the flying capacitor samples the source, then shares
    # charge with hold. Exact transfer in the complete-settling limit.
    sin=np.sin(np.pi*fc/fs)
    ratio=2*sin*(sin+np.sqrt(1+sin**2))
    flying=hold*ratio
    h=ratio/(1+ratio-np.exp(-2j*np.pi*f/fs))
    t=1/fs
    ron=.001*t/(hold+flying)
    deck=["OpenEMLab two-phase sampled low-pass",f"V1 in 0 SIN(0 1 {fc:.17g})",
          f"Va a 0 PULSE(0 1 0 {t*.001:.17g} {t*.001:.17g} {t*.44:.17g} {t:.17g})",
          f"Vb b 0 PULSE(0 1 {t*.5:.17g} {t*.001:.17g} {t*.001:.17g} {t*.44:.17g} {t:.17g})",
          "Sa in sample a 0 phase","Sb sample out b 0 phase",
          f"Cs sample 0 {flying:.17g}",f"Ch out 0 {hold:.17g}",
          f".model phase SW(Ron={ron:.17g} Roff={ron*1e12:.17g} Vt=0.5 Vh=0.01)",
          f".tran {t*.005:.17g} {max(10/fc,100*t):.17g}",".end"]
    return dict(flying_f=float(flying),hold_f=hold,feedback=float(1/(1+ratio))),h,deck


def solve(spec,out=None):
    keys={"cutoff_hz","order","sample_hz","reference_ohm","active_r_ohm","gbw_hz","hold_f","match"}
    if set(spec)-keys:
        raise ValueError("Unexpected filter settings.")
    n=spec["order"]
    if type(n)!=int or not 1<=n<=10:
        raise ValueError("Use Butterworth order 1..10.")
    fc=_number(spec,"cutoff_hz",minimum=1e-3,maximum=1e12)
    fs=_number(spec,"sample_hz",minimum=2.05*fc,maximum=1e4*fc)
    r=_number(spec,"reference_ohm",50,minimum=1e-3,maximum=1e8)
    active_r=_number(spec,"active_r_ohm",1000,minimum=1,maximum=1e8)
    gbw=_number(spec,"gbw_hz",200*fc,minimum=fc,maximum=1e17)
    hold=_number(spec,"hold_f",1e-10,minimum=1e-16,maximum=1)
    match=spec["match"]
    if set(match)-{"frequency_hz","source_ohm","load_ohm","topology"}:
        raise ValueError("Unexpected match settings.")
    fm=_number(match,"frequency_hz",minimum=1e-3,maximum=1e12)
    rs=_number(match,"source_ohm",minimum=1e-3,maximum=1e8)
    rl=_number(match,"load_ohm",minimum=1e-3,maximum=1e8)
    omega=2*np.pi*fc
    f=np.unique(np.r_[np.geomspace(fc/100,min(fs*.49,fc*10),401),fc])
    k=int(np.searchsorted(f,fc))
    parts=_lc(n,omega,r)
    passive,reflection=_ladder(parts,f,r,r)
    active,buffered,active_deck=_active(n,omega,active_r,gbw,f)
    sos=signal.butter(n,fc,fs=fs,output="sos")
    _,digital=signal.freqz_sos(sos,worN=f,fs=fs)
    sc,switched,sc_deck=_switched(fc,fs,hold,f)
    m=_match(2*np.pi*fm,rs,rl,match.get("topology","lowpass"))
    match_f=fm*np.geomspace(.1,10,401)
    mt,mr=_ladder(m,match_f,rs,rl)
    ideal=1/np.sqrt(1+(f/fc)**(2*n))
    responses=dict(passive=passive,active=buffered,digital=digital,switched=switched)
    result=dict(order=n,cutoff_hz=fc,sample_hz=fs,match_reflection=float(abs(mr[200])),
                match_frequency_hz=fm,passive_components=parts,active_stages=active,
                switched_capacitors=sc,matching_components=m,assumptions=spec,
                prototype_magnitude_error=float(np.max(abs(abs(passive)-ideal))),
                warnings=["Ideal components. Active stages use fixed gain 100000 and one dominant pole.",
                          "Switched capacitor uses ideal sampling and complete charge sharing. No noise, alias folding or clock feedthrough.",
                          "Matching is a separate design between real resistances. External SPICE simulation remains unverified."])
    for key,h in responses.items():
        result[key+"_cutoff_dB"]=float(db(h[k]))
    if abs(result["active_cutoff_dB"]+3.0103)>.1:
        result["warnings"].append("Follower bandwidth shifts the active response by over 0.1 dB at cutoff.")
    if out is not None:
        path=Path(out)
        path.mkdir(exist_ok=True,parents=True)
        for name,deck in [("passive",_deck(parts,r,r)),("active",active_deck),
                          ("matching",_deck(m,rs,rl)),("switched",sc_deck)]:
            (path/(name+".cir")).write_text("\n".join(deck)+"\n",encoding="ascii")
        (path/"digital.json").write_text(json.dumps(dict(sample_hz=fs,
            columns=["b0","b1","b2","a0","a1","a2"],sos=sos.tolist()),indent=2)+"\n",encoding="ascii")
        columns=dict(frequency_Hz=f)
        for name,h in responses.items():
            columns[name+"_real"]=h.real
            columns[name+"_imag"]=h.imag
        columns["reflection_magnitude"]=abs(reflection)
        with (path/"sweep.csv").open("w",newline="") as stream:
            writer=csv.writer(stream)
            writer.writerow(columns)
            writer.writerows(zip(*columns.values()))
        charts=[dict(name="Normalized low-pass transfer",x=f,xlog=True,xunit="Hz",yunit="dB",
                     lines={key:db(h) for key,h in responses.items()}),
                dict(name="Unwrapped phase",x=f,xlog=True,xunit="Hz",yunit="degrees",
                     lines={key:np.rad2deg(np.unwrap(np.angle(h))) for key,h in responses.items()}),
                dict(name="Standalone matching network",x=match_f,xlog=True,xunit="Hz",yunit="magnitude",
                     lines={"reflection":abs(mr),"normalized transmission":abs(mt)})]
        report.render(path/"report.html","Filter and matching synthesis",result,charts)
    return result
