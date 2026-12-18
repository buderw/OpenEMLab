"""Differential propagation from two lengths with nominally identical launches."""
import csv
import numpy as np
from skrf.network import s2t,t2s
from scipy.constants import c
from . import network, linefit, report


def extract(f,short,long,length,estimate):
    """Track the forward eigenvalue of the long/short chain quotient."""
    if (not np.isfinite([length,estimate]).all() or length<=0 or estimate<1 or
            len(f)<3 or f[0]<=0 or not np.all(np.diff(f)>0)):
        raise ValueError("Require positive length difference, effective er >= 1 and increasing positive samples.")
    expected = 2*np.pi*f*length*np.sqrt(estimate)/c
    if expected[0]>=np.pi/2 or np.max(np.diff(expected))>=np.pi/2:
        raise ValueError("Start lower and use finer frequency steps to resolve the phase branch.")
    if any(np.shape(s)!=(len(f),2,2) or not np.isfinite(s).all() for s in (short,long)):
        raise ValueError("Channel arrays must be finite and match the frequency grid.")
    if any(np.min(abs(s[:,1,0]))<1e-6 for s in (short,long)):
        raise ValueError("Transmission null makes chain inversion unreliable.")
    a,b = s2t(short),s2t(long)
    if np.max(np.linalg.cond(a))>1e8 or np.max(np.linalg.cond(b))>1e8:
        raise ValueError("Ill-conditioned two-line chain matrices.")
    quotient = np.linalg.solve(a,b)
    roots = np.linalg.eigvals(quotient)
    if np.any(abs(roots)<1e-12):
        raise ValueError("Singular propagation root.")
    phase = np.empty(len(f))
    loss = np.empty(len(f))
    for i,row in enumerate(roots):
        target = expected[i] if not i else phase[i-1]+expected[i]-expected[i-1]
        angles = -np.angle(row)
        angles += 2*np.pi*np.rint((target-angles)/(2*np.pi))
        attenuation = -np.log(abs(row))
        # Prefer a decaying root when well separated in magnitude.
        j = np.argmin(abs(angles-target)+2*np.maximum(0,-attenuation))
        phase[i],loss[i] = angles[j],attenuation[j]
    return (loss+1j*phase)/length,abs(roots[:,0]-roots[:,1]),abs(np.linalg.det(quotient)-1)


def interpolate(short,long,phase_length,fraction):
    """Raise the chain quotient to a fractional length using tracked phase."""
    a,b=s2t(short),s2t(long)
    roots,V=np.linalg.eig(np.linalg.solve(a,b))
    if np.max(np.linalg.cond(V))>1e7:
        raise ValueError("Degenerate two-line eigenvectors. Change the length difference.")
    forward=np.argmin(abs(roots-np.exp(-phase_length[:,None])),axis=1)
    sign=np.where(np.arange(2)==forward[:,None],-1.,1.)
    angles=np.angle(roots)
    angles+=2*np.pi*np.rint((sign*phase_length.imag[:,None]-angles)/(2*np.pi))
    powers=np.exp(fraction*(np.log(abs(roots))+1j*angles))
    return t2s(a@(V*powers[:,None,:])@np.linalg.inv(V))


def solve(spec,out):
    def read(item):
        f,s,z = network.read(item["file"],item.get("order"))
        lo,hi=spec.get("band_hz",[0,np.inf])
        keep=(f>0)&(f>=lo)&(f<=hi)
        if keep.sum()<3:
            raise ValueError("Select at least three positive frequency samples.")
        f,s=f[keep],s[keep]
        mixed = network.T@s@network.T.T
        return f,mixed[:,:2,:2],z,float(np.max(abs(mixed[:,2:,:2])))
    f,a,z,ca = read(spec["short"])
    grid,b,z2,cb = read(spec["long"])
    if z!=z2 or not np.array_equal(grid,f):
        raise ValueError("Use matching frequency grids and reference impedances.")
    delta = (spec["long"]["length_mm"]-spec["short"]["length_mm"])*1e-3
    g,separation,det_error = extract(f,a,b,delta,spec["effective_er_estimate"])
    result = dict(samples=len(f),length_difference_mm=delta*1e3,
                  peak_conversion_dB=float(network.db(max(ca,cb))),
                  peak_chain_determinant_error=float(det_error.max()),
                  warnings=["Assumes identical fixtures and negligible coupling to common mode. Inspect root separation and conversion."])
    if max(ca,cb)>.1:
        result["warnings"].append("Strong differential to common conversion can bias this two-port reduction.")
    if np.any(g.real<0):
        result["warnings"].append("Negative attenuation retained. Check calibration, root selection and launch repeatability.")
    if np.min(separation)<.05:
        result["warnings"].append("Nearly coincident roots. Use another length at flagged frequencies.")
    data={"Measured":g}
    result["inputs"]=spec
    result["band_hz"]=[float(f[0]),float(f[-1])]
    if "pair" in spec:
        model=dict(spec["pair"])
        if {"points","start_hz","stop_hz","frequency_hz"} & model.keys():
            raise ValueError("The pair model inherits the measurement grid.")
        data["Model"],result["nominal_impedance_diff_ohm"]=linefit.simulate(model,f,delta*1e3)
    if "endpoint_fit" in spec:
        if "pair" not in spec:
            raise ValueError("Endpoint calibration requires a pair model.")
        data["Calibrated"],result["endpoint_fit"]=linefit.calibrate(model,f,g,b,z,spec["endpoint_fit"])
        result["warnings"].append("Effective parameters depend on assumed foil and plane spacing. They do not uniquely identify laminate or copper properties.")
    columns=dict(frequency_hz=f,root_separation=separation,determinant_error=det_error)
    charts=[]
    for name,unit,convert in [
        ("Attenuation","dB/cm",lambda v:v.real*.2/np.log(10)),
        ("Phase delay","ps/mm",lambda v:v.imag*1e9/(2*np.pi*f))]:
        lines={key:convert(v) for key,v in data.items()}
        if "Model" in lines:
            result[name+" MAE "+unit]=float(np.mean(abs(lines["Model"]-lines["Measured"])))
        if "Calibrated" in lines:
            test=f>spec["endpoint_fit"]["band_hz"][1]
            result["endpoint_fit"]["upper_"+name+"_MAE_"+unit]={
                k:float(np.mean(abs(y[test]-lines["Measured"][test]))) for k,y in lines.items() if k!="Measured"}
        charts.append(dict(name=name,x=f/1e9,xunit="GHz",yunit=unit,lines=lines))
        columns.update({key+" "+unit:y for key,y in lines.items()})
    charts.append(dict(name="Eigenvalue separation",x=f/1e9,xunit="GHz",yunit="magnitude",
                       lines={"Separation":separation}))
    if "holdout" in spec:
        grid,h,zh,ch=read(spec["holdout"])
        if z!=zh or not np.array_equal(grid,f):
            raise ValueError("Holdout must share the analysis grid and reference.")
        fraction=(spec["holdout"]["length_mm"]-spec["short"]["length_mm"])*1e-3/delta
        if not 0<fraction<1:
            raise ValueError("Holdout must be between short and long.")
        predicted=interpolate(a,b,g*delta,fraction)
        result["holdout_peak_conversion_dB"]=float(network.db(ch))
        for j,key in enumerate(("Sdd11","Sdd21")):
            y=h[:,j,0]
            yp=predicted[:,j,0]
            result[key+"_MAE_dB"]=float(np.mean(abs(network.db(y)-network.db(yp))))
            result[key+"_rms_complex"]=float(np.sqrt(np.mean(abs(y-yp)**2)))
            lines={"Measured":network.db(y),"Length interpolation":network.db(yp)}
            charts.append(dict(name="Held-out "+key,x=f/1e9,xunit="GHz",yunit="dB",lines=lines))
            columns.update({name+" "+key+"_dB":v for name,v in lines.items()})
        phase_error=np.angle(predicted[:,1,0]*np.conj(h[:,1,0]),deg=True)
        slope,_=np.polyfit(f,np.unwrap(np.deg2rad(phase_error)),1)
        result["holdout_minus_prediction_delay_ps"]=float(slope*1e12/(2*np.pi))
        columns["Sdd21_phase_error_deg"]=phase_error
        result["Sdd21_phase_MAE_deg"]=float(np.mean(abs(phase_error)))
        charts.append(dict(name="Held-out transmission phase difference",x=f/1e9,
                           xunit="GHz",yunit="degrees",lines={"Wrapped error":phase_error}))
        if "delay_fit_band_hz" in spec:
            adjusted,audit=linefit.delay_check(f,h,predicted,spec["delay_fit_band_hz"])
            result["delay_calibration"]=audit
            columns["Sdd21_delay_adjusted_error_deg"]=adjusted
            charts.append(dict(name="Transmission phase after low-band delay calibration",x=f/1e9,
                               xunit="GHz",yunit="degrees",lines={"Residual":adjusted}))
            result["warnings"].append("Delay calibration uses the middle channel at low frequencies. Only upper frequencies are reserved for this diagnostic. Raw scores remain unchanged.")
        result["warnings"].append("Holdout curves use the two measured channel lengths. Pair model errors refer only to propagation.")
    with (out/"comparison.csv").open("w",newline="",encoding="utf8") as stream:
        writer=csv.writer(stream)
        writer.writerow(columns)
        writer.writerows(zip(*columns.values()))
    report.render(out/"report.html","Differential two-length extraction",result,charts)
    return result
