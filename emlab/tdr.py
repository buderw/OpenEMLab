"""Differential step reflectometry and transmission from mixed-mode S parameters."""

import math

import numpy as np
from scipy.fft import irfft, next_fast_len
from scipy.interpolate import interp1d


def _grid(f, h, warnings):
    """Keep measured points when possible, and never infer a finer resolution."""
    step = np.diff(f)
    if f[0] > 0:
        if f[0] > 1.01 * step.max():
            raise ValueError("TDR needs a DC estimate. Extend the sweep closer to zero frequency.")
        warnings.append("DC estimated from the real part of the lowest sample. Verify long-time levels.")
        f = np.r_[0, f]
        h = np.vstack([h[0].real, h])
        step = np.diff(f)
    elif np.max(abs(h[0].imag)) > 1e-8:
        warnings.append("Discarded imaginary DC component for a real step response.")
    h[0] = h[0].real
    if not np.allclose(step, step.mean(), rtol=1e-8, atol=0):
        intervals = int(np.floor(f[-1] / step.max() + 1e-9))
        if intervals < 16:
            raise ValueError("TDR needs at least 16 resolved frequency intervals. Use a linear sweep.")
        samples = np.linspace(0, f[-1], intervals+1)
        h = interp1d(f, h, axis=0, assume_sorted=True)(samples)
        f = samples
        warnings.append("Nonuniform grid resampled linearly in complex S. Prefer a measured uniform sweep.")
    return f, h


def _steps(f, h, rise_ps, warnings):
    """Integrate the Fourier series of the impulse, retaining its DC term."""
    intervals = len(f)-1
    period_ps = 1e12*intervals/f[-1]
    if rise_ps >= period_ps / 12:
        raise ValueError("TDR rise time too long for the sweep. Reduce the frequency step.")
    sigma = rise_ps * 1e-12 / 2.5631031311  # 10-90% Gaussian step
    window = np.exp(-0.5*(2*np.pi*sigma*f)**2)
    if window[-1] > 0.01:
        warnings.append("Sweep limits the requested edge. Increase stop frequency or use a slower rise.")
    # Cosine taper removes the hard high-frequency cutoff. The resulting
    # response includes both the requested edge and the finite sweep bandwidth.
    window *= np.cos(0.5*np.pi*np.clip((f/f[-1]-0.8)/0.2, 0, 1))**2
    spectrum = np.zeros_like(h)
    k = np.arange(1, intervals+1)
    spectrum[1:] = h[1:] * (window[1:] / (2j*np.pi*k))[:,None]
    # Four times the minimum real inverse-transform length. Padding changes
    # sample spacing only. Resolution is set by the measured bandwidth.
    n = next_fast_len(8*intervals, real=True)
    samples = np.arange(n)-n//4
    fraction = samples / n
    data = np.roll(irfft(spectrum, n=n, axis=0, norm="forward"), n//4, axis=0)
    data += fraction[:,None] * h[0].real
    # Anchor the integration constant in the pre-trigger interval.
    pre = fraction < -0.125
    data -= data[pre].mean(axis=0)
    if np.max(abs(data[pre])) > 0.01 or np.max(abs(data[-n//16:] - h[0].real)) > 0.01:
        warnings.append("Step may wrap or fail to settle. Repeat with a smaller frequency step and verified DC.")
    return period_ps, fraction[~pre]*period_ps, data[~pre]


def _arrival(t, y, dc):
    if abs(dc) < 0.1:
        return None
    normalized = y/dc
    crossings = np.flatnonzero((normalized[:-1] < 0.5) & (normalized[1:] >= 0.5))
    if not crossings.size:
        return None
    i = crossings[0]
    return float(t[i]+(t[i+1]-t[i])*(0.5-normalized[i])/(normalized[i+1]-normalized[i]))


def solve(f, mixed, z0, rise_ps):
    """Return a summary and charts. Modal order is d-near,d-far,c-near,c-far."""
    f = np.asarray(f, float)
    m = np.asarray(mixed, complex)
    if (f.ndim != 1 or not 17 <= len(f) <= 100_001 or m.shape != (len(f),4,4)
            or not np.isfinite(f).all() or not np.isfinite(m).all()
            or f[0] < 0 or np.any(np.diff(f) <= 0)):
        raise ValueError("TDR requires 17 to 100001 increasing nonnegative frequencies and finite 4x4 data.")
    if not math.isfinite(z0) or z0<=0 or not math.isfinite(rise_ps) or rise_ps<=0:
        raise ValueError("Positive single-ended impedance and TDR rise time in ps required.")
    warnings = []
    h = m[:,[0,1,1,0],[0,1,0,1]].copy()
    f, h = _grid(f, h, warnings)
    period, t, data = _steps(f, h, rise_ps, warnings)
    summary = {
        "requested_rise_ps": float(rise_ps),
        "reference_diff_ohm": float(2*z0),
        "period_ps": float(period),
        "sample_interval_ps": float(t[1]-t[0]),
        "window_end_ps": float(t[-1]),
        "model": "Gaussian 10-90% incident step with cosine taper above 80% of sweep. Apparent impedance includes echoes.",
        "warnings": warnings,
    }
    impedance = {}
    for j, label in enumerate(("near","far")):
        rho = data[:,j]
        summary[f"{label}_peak_abs_reflection"] = float(abs(rho).max())
        if rho.max() >= 1-1e-6:
            warnings.append(f"{label} step reaches unity reflection. Impedance omitted due to singularity.")
            continue
        if rho.max() > 0.95 or rho.min() < -1:
            warnings.append(f"{label} reflection approaches an open or exceeds a short. Check bandwidth and ringing.")
        z = 2*z0*(1+rho)/(1-rho)
        impedance[label] = z.tolist()
        # Rank resolvable edges by apparent impedance change across a rise-time window.
        from scipy.signal import find_peaks
        half = max(1, int(np.ceil(min(rise_ps,period)/(2*(t[1]-t[0])))))
        change = z[2*half:]-z[:-2*half]
        peaks,_ = find_peaks(abs(change), height=.01*2*z0, distance=2*half)
        strongest = sorted(peaks,key=lambda i:-abs(change[i]))[:20]
        summary[f"{label}_edges"] = [
            dict(round_trip_ps=float(t[i+half]), change_ohm=float(change[i]),
                 before_ohm=float(z[i]), after_ohm=float(z[i+2*half])) for i in strongest]
        summary[f"{label}_min_ohm"] = float(z.min())
        summary[f"{label}_max_ohm"] = float(z.max())
    for j, label in enumerate(("forward", "reverse"), 2):
        summary[f"{label}_50pct_ps"] = _arrival(t, data[:,j], h[0,j].real)

    def chart(name, units, lines):
        return dict(name=name, x=t.tolist(), xunit="ps", yunit=units, lines=lines)

    charts = []
    if impedance:
        charts.append(chart("Differential TDR apparent impedance", "ohm", impedance))
    charts.append(chart("Differential TDR reflected step", "V/V",
                        {"near":data[:,0].tolist(), "far":data[:,1].tolist()}))
    charts.append(chart("Differential TDT transmitted step", "V/V",
                        {"forward":data[:,2].tolist(), "reverse":data[:,3].tolist()}))
    return summary, charts
