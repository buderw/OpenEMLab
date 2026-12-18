"""Single-ended microstrip propagation and stepped-line multiline TRL comparison."""
import csv

import numpy as np
import skrf as rf
from scipy.constants import c

from . import pair, report


def calibrate(spec):
    """Use raw ratios throughout. Keep the TRL reference at the line impedance."""
    first, last = spec["band_hz"]
    lines = spec["lines"]
    lengths = np.asarray([row["length_mm"] for row in lines],float)*1e-3
    if (len(lines)<3 or lengths[0]!=0 or not np.isfinite(lengths).all()
            or np.any(np.diff(lengths)<=0) or not 0<first<last):
        raise ValueError("Use a zero thru and at least two increasing relative lengths in a positive band.")
    grid = None
    reference = None

    def load(item, ports=2):
        nonlocal grid, reference
        n = rf.Network(str(item["file"]))
        n = n[(n.f>=first)&(n.f<=last)]
        if (len(n.f)<3 or n.nports!=ports or not np.isfinite(n.s).all() or
                not np.isfinite(n.f).all() or np.any(np.diff(n.f)<=0)):
            raise ValueError("Check measured frequency coverage, port count and finite samples.")
        if grid is None:
            grid,reference = n.f,n.z0[0,0]
        if (not np.array_equal(grid,n.f) or not np.allclose(n.z0,reference) or
                not np.isreal(reference) or not reference.real>0):
            raise ValueError("Standards and DUT must share one grid and real reference.")
        return n

    standards = [load(row) for row in lines]
    short = load(spec["short"])
    dut = load(spec["dut"])
    switches = spec.get("switch_terms")
    terms = (load(switches["forward"],1),load(switches["reverse"],1)) if switches else None
    cal = rf.calibration.NISTMultilineTRL([standards[0],short,*standards[1:]],
        [-1],lengths,er_est=spec["effective_er_estimate"],switch_terms=terms,
        z0_ref=float(reference.real))
    gamma = cal.gamma
    s = cal.apply_cal(dut).s
    if not np.isfinite(gamma).all() or not np.isfinite(s).all() or np.any(gamma.imag<=0):
        raise ValueError("Invalid TRL solution. Check line phases, thru, short and branch estimate.")
    return grid,gamma,s


def line(model, width, f):
    """Approximate an isolated microstrip using widely separated even/odd fields."""
    from skrf.media.mline import kirsching_er, kirsching_zl
    h = model["height_mm"]
    settings = dict(model)
    settings.pop("dispersion",None)
    r = pair.solve(dict(settings,kind="microstrip",width_mm=width,gap_mm=24*h,
                        length_mm=1.,padding_heights=12,frequency_hz=f.tolist()))
    modes = list(r["modes"].values())
    def mean(key):
        return np.mean([m[key] for m in modes],axis=0)
    g = mean("alpha_np_per_m")+1j*mean("beta_rad_per_m")
    zc = (mean("r_ohm_per_m")+1j*mean("x_ohm_per_m"))/g
    spread = abs(modes[0]["impedance_ohm"]-modes[1]["impedance_ohm"])
    if model.get("dispersion","static")=="kirschning":
        # Geometric dispersion only. Preserve loss and the dielectric material model.
        u,fn = width/h,f*h*1e-9
        e0 = (mean("delay_s_per_m")*c)**2
        ef = kirsching_er(u,fn,model["er"],e0)
        scale,_ = kirsching_zl(u,fn,model["er"],e0,ef,1.)
        g = g.real+1j*g.imag*np.sqrt(ef/e0)
        zc *= scale
    elif model.get("dispersion")=="complex_kirschning":
        from .materials import _relative_eps
        er=model["er"]
        bulk=er*_relative_eps(model,er,model["tan_delta"],f)
        e0=-(g*c/(2*np.pi*f))**2
        u,fn=width/h,f*h*1e-9
        ef=kirsching_er(u,fn,bulk,e0)
        scale,_=kirsching_zl(u,fn,bulk,e0,ef,1.)
        g=2j*np.pi*f*np.sqrt(ef)/c
        zc*=scale
        if (not np.isfinite(g).all() or not np.isfinite(zc).all()
                or np.min(g.real)<-1e-9 or np.min(zc.real)<=0):
            raise ValueError("Complex dispersion outside the passive propagation range.")
    elif model.get("dispersion","static")!="static":
        raise ValueError("Choose static, kirschning or complex_kirschning dispersion.")
    return g,zc,float(spread)


def step(gamma, ratio, length_m):
    """Uniform section between two identical line-impedance reference planes."""
    t = np.exp(-gamma*length_m)
    r = (ratio-1)/(ratio+1)
    denom = 1-(r*t)**2
    return r*(1-t*t)/denom,t*(1-r*r)/denom


def stepped_network(f,length,g1,z1,g2,z2,width,narrow,model):
    """Two mirrored T junctions around a uniform narrow section.

    Empirical step terms from Qucs Technical Papers, equations 11.202–206.
    """
    ratio=width/narrow
    er=model["er"]
    if not 1.5<=ratio<=3.5 or not 1<=er<=10:
        raise ValueError("Step model requires width ratio 1.5 to 3.5 and Dk 1 to 10.")
    cap=1e-15*np.sqrt(width*narrow)*((10.1*np.log10(er)+2.33)*ratio-12.6*np.log10(er)-3.17)
    ind=1e-12*model["height_mm"]*(40.5*(ratio-1)-75*np.log10(ratio)+.2*(ratio-1)**2)
    def matrix(a,b,c,d):
        return np.stack(np.broadcast_arrays(a,b,c,d),axis=1).reshape(-1,2,2)
    # Scale the transfer matrix by exp(-gamma*l) to avoid overflow.
    t=np.exp(-g2*length)
    ch,sh=(1+t*t)/2,(1-t*t)/2
    middle=matrix(ch,z2*sh,sh/z2,ch)
    fraction=z1.real*g1.imag/(z1.real*g1.imag+z2.real*g2.imag)
    jw=2j*np.pi*f
    wide=matrix(1,jw*ind*fraction,0,1)
    slim=matrix(1,jw*ind*(1-fraction),0,1)
    shunt=matrix(1,0,jw*cap,1)
    chain=wide@shunt@slim@middle@slim@shunt@wide
    a,b,c,d=chain.reshape(-1,4).T
    denominator=a+b/z1+c*z1+d
    return (a+b/z1-c*z1-d)/denominator,2*t/denominator


def fit_material(model,width,f,measured,band):
    """Estimate effective bulk parameters using only the calibration lines."""
    from scipy.optimize import least_squares
    lo,hi=band
    use=(f>=lo)&(f<=hi)
    if not 0<lo<hi or use.sum()<4 or not (f>hi).any():
        raise ValueError("Material fit needs four samples and an unused upper band.")
    target=measured[use]
    scales=np.array([np.linalg.norm(target.real),np.linalg.norm(target.imag)])
    if np.any(scales<=0):
        raise ValueError("Material fit needs measurable attenuation and phase.")
    def residual(x):
        g,_,_=line(dict(model,er=x[0],tan_delta=x[1]),width,f[use])
        delta=g-target
        return np.r_[delta.real/scales[0],delta.imag/scales[1]]
    fit=least_squares(residual,[model["er"],model["tan_delta"]],
                      bounds=([1.1,0.],[12.,.15]),diff_step=1e-4,max_nfev=20)
    if not fit.success or np.any(fit.active_mask):
        raise ValueError("No interior material fit. Check geometry, losses and reference planes.")
    return dict(model,er=float(fit.x[0]),tan_delta=float(fit.x[1]))


def solve(spec,out):
    f,meas,s = calibrate(spec)
    length = spec["dut"]["length_mm"]*1e-3
    if not np.isfinite(length) or length<=0:
        raise ValueError("Expected positive stepped section length.")
    results = dict(samples=len(f),band_hz=[float(f[0]),float(f[-1])],
                   reference="Multiline TRL line impedance",models={},source=spec.get("source",""),
                   warnings=["Single-ended uniform sections. Step fringing is omitted unless selected. No radiation or manufacturing variation.",
                             "Loss and phase depend on the assumed stack. TRL residuals include calibration error."])
    # The midpoint minimizes the sum of squared errors for a symmetric model.
    measured_reflections=s[:,[0,1],[0,1]]
    results["symmetric_reflection_rms_floor"]=float(np.sqrt(np.mean(abs(s[:,0,0]-s[:,1,1])**2))/2)
    if not spec.get("switch_terms"):
        results["warnings"].append("No switch terms supplied.")
    def curves(g,a,b):
        return dict(phase_delay_ps_mm=g.imag/(2*np.pi*f)*1e9,
                    loss_dB_cm=g.real*20/np.log(10)*.01,
                    S11_dB=20*np.log10(np.maximum(abs(a),1e-12)),
                    S21_dB=20*np.log10(np.maximum(abs(b),1e-12)))
    traces = {"Measured":curves(meas,s[:,0,0],s[:,1,0])}
    columns = {"frequency_Hz":f}
    def store(name,a,b):
        for key,y in (("S11",a),("S21",b)):
            columns[name+"_"+key+"_real"]=y.real
            columns[name+"_"+key+"_imag"]=y.imag
    store("Measured",s[:,0,0],s[:,1,0])
    columns["Measured_S22_real"]=s[:,1,1].real
    columns["Measured_S22_imag"]=s[:,1,1].imag
    phase_errors={}
    if not spec["models"]:
        raise ValueError("Supply at least one model.")
    for name,model in spec["models"].items():
        if name=="Measured":
            raise ValueError("Measured is reserved.")
        model=dict(model)
        band=model.pop("fit_band_hz",None)
        if band is not None:
            model=fit_material(model,spec["width_mm"],f,meas,band)
        g,z,d = line(model,spec["width_mm"],f)
        gd,zd,dd = line(model,spec["dut"]["width_mm"],f)
        if model.get("step_parasitics",False):
            a,b=stepped_network(f,length,g,z,gd,zd,spec["width_mm"],spec["dut"]["width_mm"],model)
            results["warnings"].append("Experimental step LC terms in "+name+". Inductance accuracy is unverified away from narrow width / height = 1.")
        else:
            a,b = step(gd,zd/z,length)
        traces[name] = curves(g,a,b)
        store(name,a,b)
        phase_errors[name]=np.angle(b*s[:,1,0].conj(),deg=True)
        columns[name+"_S21_phase_error_deg"]=phase_errors[name]
        results["models"][name] = dict(
            both_ends_reflection_rms=float(np.sqrt(np.mean(abs(a[:,None]-measured_reflections)**2))),
            both_ends_reflection_MAE_dB=float(np.mean(abs(20*np.log10(
                np.maximum(abs(a[:,None]),1e-12)/np.maximum(abs(measured_reflections),1e-12))))),
            assumptions=model, max_even_odd_split_ohm=max(d,dd),
            mean_absolute_error={k:float(np.mean(abs(y-traces["Measured"][k])))
                                 for k,y in traces[name].items()},
            S21_phase_MAE_deg=float(np.mean(abs(np.angle(b*s[:,1,0].conj(),deg=True)))),
            rms_complex_S11=float(np.sqrt(np.mean(abs(a-s[:,0,0])**2))),
            rms_complex_S21=float(np.sqrt(np.mean(abs(b-s[:,1,0])**2))))
        if band is not None:
            results["models"][name]["fit_band_hz"]=band
            results["models"][name]["upper_band_mean_absolute_error"]={
                k:float(np.mean(abs(y-traces["Measured"][k])[f>band[1]]))
                for k,y in traces[name].items()}
            results["warnings"].append("Fitted parameters include geometry and loss uncertainty. The DUT is excluded from fitting.")
    results["standards_and_geometry"]={k:v for k,v in spec.items() if k!="models"}
    charts=[]
    for key,unit in zip(traces["Measured"],["ps/mm","dB/cm","dB","dB"]):
        lines={name:t[key] for name,t in traces.items()}
        if key=="S11_dB":
            lines["Measured far end (S22)"]=20*np.log10(np.maximum(abs(s[:,1,1]),1e-12))
        charts.append(dict(name=key.replace("_"," "),x=f/1e9,xunit="GHz",yunit=unit,lines=lines))
        columns.update({name+"_"+key:y for name,y in lines.items()})
    charts.append(dict(name="Transmission phase error",x=f/1e9,xunit="GHz",yunit="degrees",lines=phase_errors))
    with (out/"comparison.csv").open("w",newline="",encoding="utf8") as stream:
        writer=csv.writer(stream)
        writer.writerow(columns)
        writer.writerows(zip(*columns.values()))
    report.render(out/"report.html","Measured microstrip and stepped line",results,charts)
    return results
