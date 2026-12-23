"""Adaptive sampling of complex S matrices on a fixed frequency grid."""
from concurrent.futures import ThreadPoolExecutor
from contextlib import nullcontext

from scipy.interpolate import CubicSpline

import numpy as np


def _predict(f,samples,targets,method):
    """Use the same frequency knots for every matrix entry and control."""
    knots=sorted(samples)
    x=f[knots]
    y=np.stack([samples[i] for i in knots])
    t=f[targets]
    right=np.searchsorted(x,t).clip(1,len(x)-1)
    left=right-1
    w=((t-x[left])/(x[right]-x[left])).reshape((-1,)+(1,)*(y.ndim-1))
    def linear(values):
        return (1-w)*values[left]+w*values[right]
    cartesian=linear(y)
    if method=="linear":
        return cartesian
    if method in ("aaa","rational"):
        from .rational import predict
        return predict(x,y,t)
    mag=np.abs(y)
    angle=np.unwrap(np.angle(y),axis=0)
    null=mag<=np.maximum(1e-12,mag.max(axis=0)*1e-6)
    fallback=null[left]|null[right]
    if method=="cubic" and len(x)>=4:
        amp=CubicSpline(x,mag)(t)
        phase=CubicSpline(x,angle)(t)
        # A null makes the global phase branch ambiguous. Keep that entry
        # Cartesian, including intervals neighboring the zero.
        mask=null.any(axis=0)
        if mask.any():
            cartesian[:,mask]=CubicSpline(x,y[:,mask])(t)
            fallback |= mask
        fallback |= amp<0
    else:
        amp,phase=linear(mag),linear(angle)
    return np.where(fallback,cartesian,amp*np.exp(1j*phase))


def sweep(f, evaluate, settings, workers=1, *, paired=False):
    """Return (S, diagnostics). evaluate(i) solves the full network at f[i]."""
    f = np.asarray(f, dtype=float)
    if (f.ndim != 1 or len(f) < 2 or not np.isfinite(f).all()
            or f[0] < 0 or np.any(np.diff(f) <= 0)):
        raise ValueError("Expected at least two increasing, finite, nonnegative frequencies.")
    if not isinstance(settings, dict) or settings.keys() - {"max_samples", "initial_samples", "tolerance", "interpolation","workers"}:
        raise ValueError("Unknown adaptive_sweep option.")
    method=settings.get("interpolation","linear")
    if method not in ("linear","phase","cubic","aaa","rational"):
        raise ValueError("Choose linear, phase, cubic or aaa interpolation.")
    workers=settings.get("workers",workers)
    if type(workers)!=int or not 1<=workers<=8:
        raise ValueError("Use 1..8 workers.")
    cap = settings.get("max_samples", len(f))
    initial = settings.get("initial_samples", 5)
    tolerance = settings.get("tolerance", .001)
    for name, count in (("max_samples", cap), ("initial_samples", initial)):
        if type(count) is not int or count < 2:
            raise ValueError(f"{name} must be an integer of at least two.")
    if type(tolerance) not in (int, float) or not np.isfinite(tolerance) or tolerance <= 0:
        raise ValueError("tolerance must be a positive finite number.")
    initial = min(initial, len(f))
    if initial > cap:
        raise ValueError("adaptive_sweep max_samples cannot cover the initial samples.")

    samples = {}

    def batch(indices):
        available=indices[:cap-len(samples)]
        results=pool.map(evaluate,available) if pool else map(evaluate,available)
        for i,value in zip(available,results):
            s=np.array(value,dtype=complex,copy=True)
            if (s.ndim!=(3 if paired else 2) or (paired and len(s)!=2)
                    or s.shape[-2]!=s.shape[-1] or not s.size
                    or (samples and s.shape!=samples[0].shape) or not np.isfinite(s).all()):
                raise ValueError(f"Expected a finite square S matrix of consistent size at index {i}.")
            samples[i]=s
        if len(available)<len(indices):
            i=indices[len(available)]
            raise ValueError(f"Unresolved adaptive sweep at {f[i]:g} Hz. Increase max_samples beyond {cap} or run a direct sweep.")

    seeds=np.linspace(0,len(f)-1,initial,dtype=int).tolist()
    pending=list(zip(seeds,seeds[1:]))
    checks=[]
    accepted=[]
    with (ThreadPoolExecutor(max_workers=workers) if workers>1 else nullcontext()) as pool:
        batch(seeds)
        while pending:
            intervals=[]
            targets=[]
            for left,right in pending:
                span=right-left
                if span<=1:
                    continue
                probes=[(left+right)//2]
                if span>=16 and method in ("cubic","aaa","rational"):
                    probes=[left+span//3,right-span//3+1]
                elif span>=8:
                    probes.insert(0,left+span//3)
                intervals.append((left,right,probes))
                targets.extend(probes)
            if not targets:
                break
            # Freeze predictions before solving any probe in the wave.
            predicted=_predict(f,samples,targets,method)
            batch(targets)
            errors_by_index={i:float(np.max(abs(samples[i]-estimate)))
                             for i,estimate in zip(targets,predicted)}
            pending=[]
            for left,right,probes in intervals:
                errors=[errors_by_index[i] for i in probes]
                if not np.isfinite(errors).all():
                    raise ValueError("Nonfinite adaptive sweep error.")
                refine=max(errors)>tolerance/2
                checks.append(dict(interval=[left,right],indices=probes,errors=errors,refined=refine))
                if refine:
                    pending.extend(zip([left,*probes],[*probes,right]))
                elif right-left>len(probes)+1:
                    accepted.extend(errors)

    indices=sorted(samples)
    result=np.empty((len(f),*samples[0].shape),dtype=complex)
    result[indices]=[samples[i] for i in indices]
    missing=[i for i in range(len(f)) if i not in samples]
    if missing:
        result[missing]=_predict(f,samples,missing,method)
    if not np.isfinite(result).all():
        raise ValueError("Nonfinite interpolated response.")
    diagnostics = dict(
        method="piecewise linear complex S" if method=="linear" else method,
        interpolation=method, workers=workers, tolerance=tolerance, max_samples=cap,
        initial_samples=initial, direct_samples=len(indices), interpolated_samples=len(f) - len(indices),
        direct_indices=indices, direct_frequency_hz=f[indices].tolist(), checks=checks,
        max_accepted_error=max(accepted, default=0.0),
        max_observed_error=max((max(c["errors"]) for c in checks), default=0.0),
    )
    return result, diagnostics
