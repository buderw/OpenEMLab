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
    elif model.get("dispersion","static")!="static":
        raise ValueError("Choose static or kirschning dispersion.")
    return g,zc,float(spread)


def step(gamma, ratio, length_m):
    """Uniform section between two identical line-impedance reference planes."""
    t = np.exp(-gamma*length_m)
    r = (ratio-1)/(ratio+1)
    denom = 1-(r*t)**2
    return r*(1-t*t)/denom,t*(1-r*r)/denom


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
                   warnings=["Single-ended uniform sections. Step fringing, radiation and manufacturing variation are omitted.",
                             "Loss and phase depend on the assumed stack. TRL residuals include calibration error."])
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
        a,b = step(gd,zd/z,length)
        traces[name] = curves(g,a,b)
        store(name,a,b)
        results["models"][name] = dict(
            assumptions=model, max_even_odd_split_ohm=max(d,dd),
            mean_absolute_error={k:float(np.mean(abs(y-traces["Measured"][k])))
                                 for k,y in traces[name].items()},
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
        charts.append(dict(name=key.replace("_"," "),x=f/1e9,xunit="GHz",yunit=unit,lines=lines))
        columns.update({name+"_"+key:y for name,y in lines.items()})
    with (out/"comparison.csv").open("w",newline="",encoding="utf8") as stream:
        writer=csv.writer(stream)
        writer.writerow(columns)
        writer.writerows(zip(*columns.values()))
    report.render(out/"report.html","Measured microstrip and stepped line",results,charts)
    return results
