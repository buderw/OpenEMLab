"""Wide parallel laminations with through-thickness field diffusion."""
from itertools import combinations
from pathlib import Path
import csv
import numpy as np
from . import report

MU = 4e-7*np.pi


def _positive(x):
    if isinstance(x,bool) or not isinstance(x,(int,float)) or not np.isfinite(x) or x<=0:
        raise ValueError("Expected a positive finite dimension or conductivity.")
    return x


def impedance(f, length, width, thickness, gaps, sigma, feed):
    """Loop matrix in ohms, positive through feed, negative through each return."""
    n=len(thickness)
    currents=-np.delete(np.eye(n),feed,axis=1)
    currents[feed]=1
    top=currents.cumsum(axis=0)
    avg=top-currents/2
    jwmu=2j*np.pi*f*MU
    if f==0:
        differential=1/(sigma*thickness)
        common=np.zeros(n)
    else:
        k=np.sqrt(jwmu*sigma)
        t=np.tanh(k*thickness/2)
        differential=k/(2*sigma*t)
        common=2*k*t/sigma
    # Difference and mean surface fields excite even and odd current modes.
    z=(currents.T*differential)@currents+(avg.T*common)@avg
    return length/width*(z+jwmu*(top[:-1].T*gaps)@top[:-1])


def solve(spec,out=None):
    length=_positive(spec["length_mm"])*.001
    width=_positive(spec["width_mm"])*.001
    layers=spec["plates"]
    n=len(layers)
    if not 2<=n<=10 or len(spec["gaps_mm"])!=n-1:
        raise ValueError("Use two to ten plates and one gap per interface.")
    names=[p["name"] for p in layers]
    if any(not isinstance(k,str) or not k for k in names) or len(set(names))!=n:
        raise ValueError("Use unique plate names.")
    feed=names.index(spec["feed"])
    returns=names[:feed]+names[feed+1:]
    d=np.array([_positive(p["thickness_mm"]) for p in layers])*.001
    sigma=np.array([_positive(p.get("conductivity_S_m",58e6)) for p in layers])
    gaps=np.array([_positive(x) for x in spec["gaps_mm"]])*.001
    count=spec.get("return_count",1)
    if type(count)!=int or not 1<=count<n:
        raise ValueError("Invalid return_count.")
    f=np.array([_positive(x) for x in spec["frequency_hz"]],float)
    if not 2<=len(f)<=2001 or np.any(np.diff(f)<=0):
        raise ValueError("Give 2 to 2001 increasing positive frequencies.")
    amps=_positive(spec["current_rms_A"])
    z=np.array([impedance(x,length,width,d,gaps,sigma,feed) for x in f])
    dc=impedance(0,length,width,d,gaps,sigma,feed).real
    options=[]
    for pick in combinations(range(n-1),count):
        # Ideal ties at both ends constrain every selected loop voltage equally.
        sub=z[:,pick,:][:,:,pick]
        adm=np.linalg.solve(sub,np.ones((*sub.shape[:2],1)))[:,:,0]
        eq=1/adm.sum(axis=1)
        shares=adm*eq[:,None]
        options.append(dict(returns=[returns[j] for j in pick],
                            peak_drop_V=float(np.abs(eq).max()*amps),
                            loss_W=(eq.real*amps**2).tolist(),
                            inductance_nH=(eq.imag/(2*np.pi*f)*1e9).tolist(),
                            fractions_real=shares.real.tolist(),fractions_imag=shares.imag.tolist()))
    options.sort(key=lambda a:a["peak_drop_V"])
    best=options[0]
    warnings=["Wide nonmagnetic plates with ideal ties. Omits edge fringing, joints, dielectric currents and propagation."]
    if (sum(d)+sum(gaps))*10>width:
        warnings.append("Stack height exceeds one tenth of plate width. Verify fringing.")
    if f[-1]*length>15e6:
        warnings.append("Length exceeds one twentieth of a free-space wavelength. Check distributed effects.")
    result=dict(headline=f'{best["peak_drop_V"]:.5g} V worst drop with '+", ".join(best["returns"]),
                peak_drop_V=best["peak_drop_V"],return_order=returns,ranked=options,
                dc_ohm=dc.tolist(),frequency_hz=f.tolist(),R_ohm=z.real.tolist(),
                L_H=(z.imag/(2*np.pi*f[:,None,None])).tolist(),warnings=warnings,assumptions=spec)
    if out:
        with (Path(out)/"matrices.csv").open("w",newline="",encoding="utf8") as stream:
            writer=csv.writer(stream)
            writer.writerow(["Hz","row_return","column_return","R_ohm","L_H"])
            for x,matrix in zip(f,z):
                for (i,j),v in np.ndenumerate(matrix):
                    writer.writerow([x,returns[i],returns[j],v.real,v.imag/(2*np.pi*x)])
        charts=[dict(name=title,x=f,xunit="Hz",yunit=unit,
                     lines={str(k+1)+" "+", ".join(a["returns"]):a[key] for k,a in enumerate(options[:6])})
                for key,title,unit in [("loss_W","Copper dissipation","W"),("inductance_nH","Loop inductance","nH")]]
        report.render(Path(out)/"report.html","Laminated busbar returns",result,charts)
    return result
