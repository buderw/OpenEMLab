"""Optional conditioning and discrete-time diagnostics of a selected four-port."""
import numpy as np
from .network import read_info


def impulse_check(f,s):
    # Even spectral taper suppresses band-edge ringing. Wrapped samples near
    # zero lag include the symmetric taper's main lobe and are excluded.
    if len(f)<17 or f[0]!=0 or not np.allclose(np.diff(f),f[1],rtol=1e-8,atol=0):
        raise ValueError("Impulse check requires at least 17 uniform samples starting at DC.")
    if np.max(abs(s[0].imag))>1e-7:
        raise ValueError("Impulse check needs a real DC matrix.")
    taper=.5+.5*np.cos(np.linspace(0,np.pi,len(f)))
    h=np.fft.irfft(s*taper[:,None,None],axis=0)
    energy=np.sum(h*h,axis=0)
    early=np.sum(h[len(h)//2+1:-2]**2,axis=0)
    ratio=np.divide(early,energy,out=np.zeros_like(energy),where=energy>1e-14*energy.max())
    i,j=np.unravel_index(ratio.argmax(),ratio.shape)
    return dict(max_negative_energy_fraction=float(ratio.max()),port=[int(i)+1,int(j)+1],
                step_ps=1e12/(2*float(f[-1])),period_ps=1e12/float(f[1]),
                time_ps=(np.arange(len(h))-len(h)//2)*1e12/(2*f[-1]),
                impulse=np.fft.fftshift(h[:,i,j]))


def project(s):
    u,sigma,v=np.linalg.svd(s)
    return (u*np.minimum(sigma,1)[:,None,:])@v


def solve(spec):
    f,raw,z0,info=read_info(spec["file"],spec.get("order"),spec.get("z0_ohm"))
    s=raw.copy()
    size=spec.get("smooth_points",1)
    if type(size)!=int or size<1 or size%2==0 or size>min(len(f),101):
        raise ValueError("Choose an odd smoothing window up to 101 points within the sweep.")
    warnings=[]
    if size>1:
        if not np.allclose(np.diff(f),f[1]-f[0],rtol=1e-8,atol=0):
            raise ValueError("Smoothing needs uniform spacing.")
        from scipy.ndimage import uniform_filter1d
        s=uniform_filter1d(s,size,axis=0,mode="nearest")
        if f[0]==0:
            s[0]=raw[0]
        warnings.append("Complex moving average can attenuate long-delay responses and smear narrow resonances.")
    for flag in ("enforce_sampled_passivity","check_impulse"):
        if type(spec.get(flag,False))!=bool:
            raise ValueError(flag+" must be boolean.")
    if spec.get("enforce_sampled_passivity"):
        s=project(s)
        warnings.append("Singular values clipped per sample. Inter-sample behavior and causality remain unverified.")
    metrics=dict(original_peak_sigma=float(np.linalg.svd(raw,compute_uv=False).max()),
                 peak_complex_change=float(abs(s-raw).max()),smooth_points=size)
    if spec.get("check_impulse"):
        metrics["impulse_check"]=impulse_check(f,s)
        warnings.append("Wrapped negative-time energy can arise from long delay, finite bandwidth or aliasing. This screen cannot prove causality.")
    return dict(frequency_hz=f.tolist(),s_real=s.real.tolist(),s_imag=s.imag.tolist(),z0_ohm=z0,
                touchstone=info,conditioning=metrics,warnings=warnings)
