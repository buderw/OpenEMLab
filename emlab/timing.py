"""Linear, resistively terminated timing exploration. Internal time axes in ps."""
from pathlib import Path
import numpy as np
from scipy.signal import max_len_seq
import skrf as rf
from .network import read, T


def transfer(path,cache=None):
    cache = {} if cache is None else cache
    if "file" in path:
        name = Path(path["file"])
        if name.suffix.lower()==".s4p":
            order = tuple(path.get("order",[1,2,3,4]))
            key = (name,order,path.get("z0_ohm"))
            if key not in cache:
                cache[key] = read(*key)
            f,s,ref = cache[key]
            mode = path.get("mode","differential")
            indices = {"differential": (1,0),"positive": (2,0),"negative": (3,1),
                       "fext_to_positive": (2,1),"fext_to_negative": (3,0),
                       "next_to_positive": (0,1),"next_to_negative": (1,0)}
            if mode not in indices:
                raise ValueError("Unknown path mode.")
            i,j = indices[mode]
            if path.get("reverse") and "_to_" in mode:
                i,j = i^2,j^2
            elif path.get("reverse"):
                i,j = j,i
            if mode=="differential":
                s,ref = T@s@T.T, 2*ref
        elif name.suffix.lower()==".s2p":
            if name not in cache:
                cache[name] = rf.Network(str(name))
            n = cache[name]
            f,s,ref = n.f,n.s,n.z0[0,0].real
            if not np.allclose(n.z0,ref):
                raise ValueError("S2P needs equal real references.")
            i,j = (0,1) if path.get("reverse") else (1,0)
        else:
            raise ValueError("Use an S2P or S4P channel.")
        # Voltage transfer normalized to the ideal zero-length resistive divider.
        rs,rl = float(path.get("source_ohm",ref)),float(path.get("load_ohm",ref))
        if min(rs,rl)<=0 or not np.isfinite([rs,rl]).all():
            raise ValueError("Source and load must be positive resistances.")
        gs,gl = (rs-ref)/(rs+ref),(rl-ref)/(rl+ref)
        denom = (1-gs*s[:,j,j])*(1-gl*s[:,i,i])-gs*gl*s[:,i,j]*s[:,j,i]
        if np.any(abs(denom)<1e-12):
            raise ValueError("Singular loaded network.")
        h = s[:,i,j]*(1-gs*gl)/denom
    else:
        if "delay_ps" not in path:
            raise ValueError("Path needs a file or a delay_ps.")
        return None, None, float(path["delay_ps"])
    if len(f)<2 or f[0]<0 or np.any(np.diff(f)<=0) or not np.isfinite(h).all():
        raise ValueError("Invalid frequency sample grid or channel.")
    return f,h,float(path.get("delay_ps",0))


def response(path, bits, ui, rise, spui, warnings, cache):
    f,h,offset = transfer(path,cache)
    x = np.repeat(bits.astype(float)*2-1,spui)
    freq = np.fft.rfftfreq(len(x),ui*1e-12/spui)
    ny = 0.5e12/ui
    # Center NRZ transitions on integer UI boundaries. Gaussian TX 10-90 rise time.
    gain = np.exp(-0.5*(2*np.pi*freq*rise*1e-12/2.563103)**2)
    gain = gain * np.exp(-2j*np.pi*freq*(offset+ui/(2*spui))*1e-12)
    if f is not None:
        if f[-1] < ny:
            raise ValueError("Channel does not reach Nyquist.")
        if f[0] > 0:
            warnings.add("DC estimated from real part of lowest frequency sample.")
            f,h = np.r_[0,f],np.r_[h[0].real,h]
        if f[-1] < 5*ny:
            warnings.add("Limited channel bandwidth (<5x Nyquist). Check edge and eye sensitivity.")
        phase = np.unwrap(np.angle(h))
        if np.max(np.abs(np.diff(phase)))>0.8*np.pi:
            warnings.add("Coarse phase sampling. Check frequency spacing and absolute delay.")
        # Remove bulk phase before complex interpolation to reduce artificial loss.
        n = max(2,int(np.searchsorted(f,ny,side="right")))
        bulk = 0 if "_to_" in path.get("mode","") else -np.polyfit(f[:n],phase[:n],1)[0]/(2*np.pi)
        gain *= np.interp(freq,f,h*np.exp(2j*np.pi*f*bulk),right=0j)*np.exp(-2j*np.pi*freq*bulk)
        offset += bulk*1e12
    return np.fft.irfft(np.fft.rfft(x)*gain,n=len(x)), offset


def crossing(wave, estimate, dt, spui):
    k = np.arange(round(estimate/dt)-spui,round(estimate/dt)+spui+1)
    y = wave[k%len(wave)]
    crossings = np.flatnonzero((y[:-1]<=0)&(y[1:]>0))
    if len(crossings)==0 or np.ptp(y)<1e-6:
        raise ValueError("No rising strobe crossing. Check polarity and attenuation.")
    t = (k[crossings]-y[crossings]/np.diff(y)[crossings])*dt
    return float(t[np.argmin(abs(t-estimate))])


def evaluate(spec):
    rate = float(spec["rate_mtps"])
    spui = int(spec.get("samples_per_ui",128))
    rise = float(spec["rise_ps"])
    order = int(spec.get("prbs_order",7))
    if not (rate>0 and rise>0 and 32<=spui<=512 and 5<=order<=11):
        raise ValueError("Need positive rate/rise, 32..512 samples/UI and PRBS order 5..11.")
    ui = 1e6/rate
    dt = ui/spui
    setup,hold,jitter,threshold = [float(spec.get(k,0)) for k in
        ["setup_ps","hold_ps","uncertainty_ps","min_abs_level"]]
    if not np.isfinite([rate,rise,setup,hold,jitter,threshold]).all() or min(setup,hold,jitter,threshold)<0 or threshold>=1:
        raise ValueError("Invalid timing budget or normalized threshold.")
    warnings = set()
    cache = {}
    bits = max_len_seq(order)[0].astype(float)
    strobe = spec["strobe"]
    wave,estimate = response(strobe,np.array([1,0]),ui,rise,spui,warnings,cache)
    edge = crossing(wave,estimate,dt,spui)
    sample = edge+float(spec.get("sample_phase_ui",0.5))*ui+float(spec.get("training_ps",0))
    rows,eyes = {},{}
    step = np.arange(-spui,spui+1)
    phase_margin = np.full(len(step),np.inf)
    if not spec["data"]:
        raise ValueError("Need at least one data path.")
    for name,path in spec["data"].items():
        w,delay = response(path,bits,ui,rise,spui,warnings,cache)
        alternating,_ = response(path,np.array([1,0]),ui,rise,spui,warnings,cache)
        delay = crossing(alternating,delay,dt,spui)
        for aggressor in path.get("aggressors",[]):
            if (aggressor.get("mode") not in ("fext_to_positive","fext_to_negative","next_to_positive","next_to_negative")
                    or not str(aggressor.get("file","")).lower().endswith(".s4p")
                    or any(k in p for k in ("load_ohm","source_ohm") for p in (path,aggressor))):
                raise ValueError("Use matched S4P NEXT/FEXT aggressors and matched victim terminations.")
            shifted = np.roll(bits,int(aggressor.get("shift_bits",1)))
            noise,_ = response(aggressor,shifted,ui,rise,spui,warnings,cache)
            w += float(aggressor.get("amplitude",1))*noise
            warnings.add("Crosstalk uses selected periodic aggressors. Delay/skew uses the quiet victim.")
        center = sample+float(path.get("deskew_ps",0))
        # Keep the bit index, including whole-UI skew relative to the strobe.
        loc = (np.arange(len(bits))[:,None]*spui+center/dt+step)
        k = np.floor(loc).astype(int)
        eye = w[k%len(w)] + (loc-k)*(w[(k+1)%len(w)]-w[k%len(w)])
        high = eye[bits==1].min(axis=0)
        low = eye[bits==0].max(axis=0)
        valid = (high>threshold)&(low< -threshold)
        # For every phase find the contiguous valid samples on either side.
        index = np.arange(len(step))
        before = np.maximum.accumulate(np.where(valid,-1,index))
        after = np.minimum.accumulate(np.where(valid,len(index),index)[::-1])[::-1]
        margins = np.minimum((index-before-1)*dt-setup,(after-index-1)*dt-hold)-jitter
        phase_margin = np.minimum(phase_margin,margins)
        def distance(side):
            bad = np.flatnonzero(~side)
            return float((bad[0]-1 if len(bad) else len(side)-1)*dt) if side[0] else 0.
        left,right = distance(valid[spui::-1]),distance(valid[spui:])
        sm,hm = left-setup-jitter,right-hold-jitter
        rows[name] = dict(delay_ps=float(delay), skew_ps=float(delay-edge),
            sample_ps=center, left_open_ps=left, right_open_ps=right,
            setup_margin_ps=sm,hold_margin_ps=hm,
            eye_height_at_sample=float(high[spui]-low[spui]),
            within_budget=bool(valid[spui] and sm>=0 and hm>=0))
        eyes[name] = dict(time_ps=(step*dt).tolist(), traces=eye[:128].tolist(),
                          high_min=high.tolist(), low_max=low.tolist())
    limits = {}
    if all(row["left_open_ps"]>0 and row["right_open_ps"]>0 for row in rows.values()):
        lower = max(-r["setup_margin_ps"] for r in rows.values())
        upper = min(r["hold_margin_ps"] for r in rows.values())
        limits = dict(min_adjust_ps=lower,max_adjust_ps=upper,
                      feasible=lower<=upper,center_adjust_ps=(lower+upper)/2,
                      centered_worst_margin_ps=(upper-lower)/2)
    best = int(np.argmax(phase_margin))
    sweep = dict(offset_ps=(step*dt).tolist(),margin_ps=phase_margin.tolist(),
                 best_adjust_ps=float(step[best]*dt),best_margin_ps=float(phase_margin[best]))
    return dict(rate_mtps=rate, ui_ps=ui, resolution_ps=dt, strobe_delay_ps=edge,
                phase_sweep=sweep,
                shared_sample_adjustment=limits,
                sample_ps=sample, data=rows, warnings=sorted(warnings),
                within_budget=all(v["within_budget"] for v in rows.values())), eyes
