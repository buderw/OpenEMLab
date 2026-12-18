"""Calibrate an effective homogeneous stripline using endpoint coupons only."""
import numpy as np
from scipy.optimize import least_squares
from . import pair, tdr


def simulate(model,f,length_mm):
    r=pair.solve(dict(model,length_mm=length_mm,frequency_hz=f.tolist()))
    odd=r["modes"]["odd"]
    return (np.asarray(odd["alpha_np_per_m"])+1j*np.asarray(odd["beta_rad_per_m"]),
            r["impedance_diff_ohm"])


def calibrate(model,f,g,long,z0,settings):
    if (model.get("kind")!="stripline" or model.get("dielectric_model")!="wideband"
            or any(k in model for k in ("above_layers","below_layers","face_roughness",
                                        "trace_roughness","plane_roughness"))):
        raise ValueError("Fit requires a homogeneous wideband stripline without preset roughness.")
    lo,hi=settings["band_hz"]
    use=(f>=lo)&(f<=hi)
    if not 0<lo<hi or use.sum()<16 or (f>hi).sum()<4:
        raise ValueError("Reserve at least four upper samples after the fit band.")
    warnings=[]
    if not np.isfinite(settings["rise_ps"]) or settings["rise_ps"]<=0:
        raise ValueError("Set a positive TDR rise time.")
    grid,signal=tdr._grid(f[f<=hi],long[f<=hi,:1,0].copy(),warnings)
    _,t,v=tdr._steps(grid,signal,settings["rise_ps"],warnings)
    start,end=settings["window_ps"]
    gate=(t>=start)&(t<=end)
    if start<0 or gate.sum()<4 or end>t[-1] or np.max(abs(v[gate]))>=1:
        raise ValueError("Select a stable positive-time impedance plateau.")
    impedances=2*z0*(1+v[gate])/(1-v[gate])
    target=float(np.median(impedances))
    goal=g[use]
    if not np.isfinite(goal).all() or min(np.linalg.norm(goal.real),np.linalg.norm(goal.imag))<=0:
        raise ValueError("Fit needs finite attenuation and phase.")
    def setup(x):
        surface=dict(model="huray",surface_ratio=float(x[2]),radius_um=settings["radius_um"])
        return dict(model,er=float(x[0]),tan_delta=float(x[1]),trace_roughness=surface,
                    plane_roughness=surface,thickness_mm=settings["thickness_mm"],
                    height_mm=settings["height_mm"],top_height_mm=settings["height_mm"])
    def cost(x):
        delta=simulate(setup(x),f[use],1.)[0]-goal
        return np.r_[delta.real/np.linalg.norm(goal.real),delta.imag/np.linalg.norm(goal.imag)]
    fit=least_squares(cost,[model["er"],model["tan_delta"],1.],
                      bounds=([1.1,0.,0.],[12.,.1,10.]),diff_step=1e-4,max_nfev=60)
    if not fit.success or np.any(fit.active_mask):
        raise ValueError("Unresolved effective stack fit. Recheck the assumed cross section.")
    calibrated=setup(fit.x)
    result,z=simulate(calibrated,f,1.)
    if abs(z/target-1)>.1:
        raise ValueError("Effective stripline impedance differs from the TDR median by over 10%. Check dimensions.")
    audit=dict(model=calibrated,fit_band_hz=[lo,hi],impedance_diff_ohm=z,
                       tdr_median_ohm=target,tdr_range_ohm=[float(impedances.min()),float(impedances.max())],
                       tdr_warnings=warnings,scaled_jacobian_condition=float(np.linalg.cond(fit.jac*fit.x)))


    if "mesh_levels" in settings:
        levels=settings["mesh_levels"]
        if (not isinstance(levels,list) or not 1<=len(levels)<=4 or
            any(type(n)!=int or n>128 for n in levels) or
            np.any(np.diff([model.get("cells_per_height",16),*levels])<=0)):
            raise ValueError("Specify up to four increasing finer mesh levels through 128.")
        history=[]
        for n in levels:
            fine,impedance=simulate(dict(calibrated,cells_per_height=n),f,1.)
            diff=fine-result
            history.append(dict(cells_per_height=n,impedance_diff_ohm=impedance,
                                peak_change_dB_cm=float(np.max(abs(diff.real))*.2/np.log(10)),
                                peak_change_ps_mm=float(np.max(abs(diff.imag)*1e9/(2*np.pi*f)))))
        audit["fixed_fit_mesh_check"]=history
    return result,audit


def delay_check(f,observed,predicted,band):
    """Estimate delay on a declared low band and score only later points."""
    lo,hi=band
    train=(f>=lo)&(f<=hi)
    test=f>hi
    if not 0<lo<hi or train.sum()<4 or test.sum()<4:
        raise ValueError("Delay calibration and validation need four points each.")
    y,yp=observed[:,1,0],predicted[:,1,0]
    if min(abs(y).min(),abs(yp).min())<1e-6:
        raise ValueError("Transmission null prevents reliable phase calibration.")
    phase=np.angle(yp*y.conj())
    slope=np.polyfit(f[train],np.unwrap(phase[train]),1)[0]
    adjusted=yp*np.exp(-1j*slope*f)
    error=np.angle(adjusted*y.conj(),deg=True)
    def rms(a):
        return float(np.sqrt(np.mean(abs(a[test])**2)))
    return error,dict(fit_band_hz=[lo,hi],delay_ps=float(slope*1e12/(2*np.pi)),
                      upper_raw_phase_MAE_deg=float(abs(np.rad2deg(phase[test])).mean()),
                      upper_adjusted_phase_MAE_deg=float(abs(error[test]).mean()),
                      upper_raw_rms_complex=rms(yp-y),upper_adjusted_rms_complex=rms(adjusted-y))
