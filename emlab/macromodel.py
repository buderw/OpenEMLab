"""Stable four-port rational fits, SPICE synthesis and continuous-time wave replay."""
import csv
import json
from pathlib import Path
import warnings

import numpy as np
from scipy.signal import lsim
from skrf import Network
from skrf.vectorFitting import VectorFitting

from . import network, report


def _matrices(state):
    a,b,c,d = (np.asarray(state[key],float) for key in "ABCD")
    if a.ndim!=2 or not 1<=len(a)<=96 or a.shape!=(len(a),len(a)):
        raise ValueError("Expected a square A with 1..96 states.")
    if b.shape!=(len(a),4) or c.shape!=(4,len(a)) or d.shape!=(4,4):
        raise ValueError("Only four-port state matrices are supported.")
    if any(not np.isfinite(m).all() for m in (a,b,c,d)):
        raise ValueError("Nonfinite state-space coefficients.")
    if np.any(np.linalg.eigvals(a).real>=0):
        raise ValueError("Only strictly stable poles are supported.")
    return a,b,c,d


def frequency_response(state,f):
    """Reconstruct power-wave S at frequencies in Hz."""
    a,b,c,d=_matrices(state)
    f=np.asarray(f,float)
    if f.ndim!=1 or not len(f) or not np.isfinite(f).all() or np.any(f<0):
        raise ValueError("Specify finite nonnegative frequencies in Hz.")
    unit=2j*np.pi*np.eye(len(a))
    return np.array([d+c@np.linalg.solve(hz*unit-a,b) for hz in f])


def replay(state,drive):
    """Zero initial state with linearly interpolated incident power waves."""
    a,b,c,d=_matrices(state)
    time=np.asarray(drive["time_ps"],float)
    u=np.asarray(drive["incident"],float)
    if (time.ndim!=1 or not 2<=len(time)<=50000 or time[0]!=0 or
            not np.isfinite(time).all() or np.any(np.diff(time)<=0) or
            not np.allclose(np.diff(time),time[1],rtol=1e-9,atol=0)):
        raise ValueError("Use 2..50000 equally spaced samples in ps starting at zero.")
    if u.shape!=(len(time),4) or not np.isfinite(u).all():
        raise ValueError("Supply four finite incident waves at each sample.")
    _,outgoing,_=lsim((a,b,c,d),u,time*1e-12)
    if not np.isfinite(outgoing).all():
        raise ValueError("Nonfinite transient solution.")
    return outgoing


def _bands(fit):
    return [[float(lo),float(hi) if np.isfinite(hi) else None]
            for lo,hi in fit.passivity_test()]


def _sample_fit(fit,f):
    return np.array([[fit.get_model_response(i,j,f) for j in range(4)]
                     for i in range(4)]).transpose(2,0,1)


def _table(path,columns):
    with path.open("w",newline="",encoding="utf8") as stream:
        writer=csv.writer(stream)
        writer.writerow(columns)
        writer.writerows(zip(*columns.values()))


def solve(spec,out=None):
    f,s,z,ports=network.read_info(spec["file"],spec.get("order"),spec.get("z0_ohm"))
    nr,nc=spec.get("real_poles",1),spec.get("complex_pairs",1)
    enforce=spec.get("enforce",True)
    if (any(type(n)!=int or n<0 for n in (nr,nc)) or not 1<=nr+2*nc<=24 or
            not max(4,nr+2*nc+1)<=len(f)<=10001):
        raise ValueError("Choose order 1..24 below sweep length, with 4..10001 samples.")
    if type(enforce)!=bool:
        raise ValueError("Set enforce to true or false.")
    if np.max(abs(s-s.transpose(0,2,1)))>1e-8:
        raise ValueError("The rational passivity test requires reciprocal input.")
    fit=VectorFitting(Network(f=f,s=(s+s.transpose(0,2,1))/2,z0=z,f_unit="hz"))
    notes=["Strictly proper rational approximation. Check error at independent frequencies before relying on the model.",
           "Transient uses extrapolated dynamics outside the fit band. No external SPICE correlation."]
    with warnings.catch_warnings(record=True) as issued:
        warnings.simplefilter("always")
        try:
            fit.vector_fit(n_poles_real=nr,n_poles_cmplx=nc,fit_constant=False,
                           fit_proportional=False,enforce_dc=(nr+2*nc>1))
            initial=_sample_fit(fit,f)
            before=_bands(fit)
            if enforce and before:
                fit.passivity_enforce(n_samples=401,preserve_dc=False)
            after=_bands(fit)
        except np.linalg.LinAlgError as exc:
            raise ValueError("Ill-conditioned fit. Adjust sweep or order.") from exc
        notes.extend(dict.fromkeys("During fitting: "+str(w.message) for w in issued))
    a,b,c,d,e=fit._get_ABCDE()
    if np.any(e):
        raise ValueError("An improper term prevents direct state replay.")
    state=dict(A=a.tolist(),B=b.tolist(),C=c.tolist(),D=d.tolist(),
               z0_ohm=z,port_order=["near+","near-","far+","far-"],time_unit="s")
    predicted=frequency_response(state,f)
    if not np.allclose(predicted,_sample_fit(fit,f),atol=1e-8,rtol=1e-7):
        raise ValueError("State replay differs from the pole-residue response.")
    sigma=np.linalg.svd(predicted,compute_uv=False)[:,0]
    passive=not after and sigma.max()<=1+1e-8
    if not passive:
        if enforce:
            raise ValueError("Passivity enforcement failed. Refit with another order.")
        notes.append("Nonpassive fit. Do not use as a passive component.")
    error=abs(predicted-s)
    if error.max()>.01:
        notes.append("Peak absolute complex error exceeds 0.01. Inspect the fit order and frequency span.")
    result=dict(peak_complex_error=float(error.max()),rms_complex_error=float(np.sqrt(np.mean(error**2))),
                peak_before_enforcement=float(abs(initial-s).max()),state_count=len(a),
                passive=bool(passive),enforcement_applied=bool(before and enforce),
                violation_bands_before_Hz=before,violation_bands_after_Hz=after,
                peak_sampled_sigma=float(sigma.max()),input_ports=ports,warnings=notes)
    raw,model=network.T@s@network.T.T,network.T@predicted@network.T.T
    charts=[]
    for i,label in enumerate(["Differential reflection","Differential transmission"]):
        charts.append(dict(name=label,x=f/1e9,xunit="GHz",yunit="dB",
                           lines={"input":network.db(raw[:,i,0]),"fit":network.db(model[:,i,0])}))
    charts.append(dict(name="Worst complex error over 16 terms",x=f/1e9,xunit="GHz",yunit="absolute",
                       lines={"initial":np.max(abs(initial-s),axis=(1,2)),"final":error.max(axis=(1,2))}))
    charts.append(dict(name="Largest singular value",x=f/1e9,xunit="GHz",yunit="ratio",
                       lines={"fit":sigma,"limit":np.ones(len(f))}))
    drive=spec.get("drive")
    if drive is None:
        # A smooth near differential pulse, sampled on a grid scaled to the fit band.
        t=np.linspace(0,10/f[-1],401)
        pulse=np.exp(-.5*((t*f[-1]-4)/.85)**2)/np.sqrt(2)
        drive=dict(time_ps=t*1e12,incident=np.column_stack((pulse,-pulse,0*pulse,0*pulse)))
    y=replay(state,drive)
    u=np.asarray(drive["incident"])
    charts.append(dict(name="Differential pulse replay",x=drive["time_ps"],xunit="ps",yunit="sqrt(W)",
                       lines={"near incident":u@network.T[0],"near reflected":y@network.T[0],
                              "far outgoing":y@network.T[1]}))
    if out is not None:
        path=Path(out)
        path.mkdir(exist_ok=True,parents=True)
        fit.write_spice_subcircuit_s(str(path/"model.cir"),fitted_model_name="OpenEMLab4",
                                     create_reference_pins=True)
        (path/"state.json").write_text(json.dumps(state,indent=2,allow_nan=False)+"\n",encoding="utf8")
        sweep=dict(frequency_Hz=f,peak_complex_error=error.max(axis=(1,2)),sigma=sigma)
        for i,j in np.ndindex(4,4):
            sweep[f"S{i+1}{j+1}_real"]=predicted[:,i,j].real
            sweep[f"S{i+1}{j+1}_imag"]=predicted[:,i,j].imag
        _table(path/"sweep.csv",sweep)
        traces=dict(time_ps=drive["time_ps"])
        for i in range(4):
            traces[f"a{i+1}"]=u[:,i]
            traces[f"b{i+1}"]=y[:,i]
        _table(path/"transient.csv",traces)
        report.render(path/"report.html","Four-port rational macromodel",result,charts)
    return result
