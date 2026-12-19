"""Single-victim NRZ AMI host. Native handles are accepted only by Python."""
from contextlib import ExitStack
import ctypes as ct
from pathlib import Path

import numpy as np
from scipy.signal import fftconvolve
from . import report, circuit, statistical

# Synthetic symbol-spaced FIR reference models, coefficients ordered by delay.
DDR5 = {"controller": [.90, -.10], "dram": [1.08, -.08],
        "clock_register": [0., .98, .02], "identity": [1.]}


class Native:
    """Explicit trusted caller-owned CDLL. One sequential session per instance."""
    def __init__(self, library, parameters, *, getwave=True):
        self.lib = library
        self.parameters = parameters.encode("ascii")
        self.getwave = getwave
        self.memory = ct.c_void_p()
        self.active = False
        doubles = ct.POINTER(ct.c_double)
        text = ct.POINTER(ct.c_char_p)
        self.lib.AMI_Init.argtypes = [doubles, ct.c_long, ct.c_long, ct.c_double, ct.c_double,
                                      ct.c_char_p, text, ct.POINTER(ct.c_void_p), text]
        self.lib.AMI_Close.argtypes = [ct.c_void_p]
        self.lib.AMI_Init.restype = self.lib.AMI_Close.restype = ct.c_long
        if getwave:
            self.lib.AMI_GetWave.argtypes = [doubles, ct.c_long, doubles, text, ct.c_void_p]
            self.lib.AMI_GetWave.restype = ct.c_long

    def init(self, impulse, dt, ui):
        if self.active:
            raise ValueError("Use separate TX and RX handles")
        msg, params = ct.c_char_p(), ct.c_char_p()
        # Convert discrete convolution weights to continuous impulse samples.
        h = np.ascontiguousarray(impulse/dt, dtype=np.float64)
        data = ct.create_string_buffer(self.parameters)
        ok = self.lib.AMI_Init(h.ctypes.data_as(ct.POINTER(ct.c_double)), len(h), 0,
                               dt, ui, data, ct.byref(params), ct.byref(self.memory), ct.byref(msg))
        if ok!=1:
            raise ValueError("AMI_Init failed")
        self.active = True
        self.clocks = []
        return h*dt

    def wave(self, samples):
        if not self.active or not self.getwave:
            raise ValueError("GetWave unavailable")
        data = np.array(samples, dtype=np.float64, order="C", copy=True)
        clock = (ct.c_double*(len(data)+2))()
        clock[0] = -1
        params = ct.c_char_p()
        if self.lib.AMI_GetWave(data.ctypes.data_as(ct.POINTER(ct.c_double)), len(data),
                                clock, ct.byref(params), self.memory)!=1:
            raise ValueError("AMI_GetWave failed")
        for t in clock:
            if t < 0:
                break
            self.clocks.append(t)
        return data

    def close(self):
        self.active = False
        if self.lib.AMI_Close(self.memory)!=1:
            raise ValueError("AMI_Close failed")
        self.memory = ct.c_void_p()


class FIR:
    getwave = True

    def __init__(self, name):
        if not isinstance(name,str) or name not in DDR5:
            raise ValueError("Select a built-in AMI preset")
        self.coefficients = DDR5[name]

    def init(self, impulse, dt, ui):
        self.spacing = round(ui/dt)
        self.history = np.zeros(self.spacing*(len(self.coefficients)-1))
        h = self.wave(impulse)
        self.history.fill(0)
        return h

    def wave(self, samples):
        n = len(self.history)
        full = np.r_[self.history,samples]
        self.history = full[:0] if not n else full[-n:]
        return sum(a*full[n-i*self.spacing:n-i*self.spacing+len(samples)]
                   for i,a in enumerate(self.coefficients))

    def close(self):
        self.history = None


def _checked(x, shape):
    if np.shape(x)!=shape or not np.isfinite(x).all():
        raise ValueError("Bad AMI output length or values")
    return np.asarray(x,float)


def _from_network(settings,dt,s):
    from . import network
    if set(settings)!={"file","order"}:
        raise ValueError("Select a Touchstone file and four one-based ports.")
    f,matrix,_=network.read(settings["file"],settings["order"])
    h=(network.T@matrix@network.T.T)[:,1,0]
    if f[0]!=0 or len(f)<3 or f[-1]<.5/(dt*s) or abs(h[0].imag)>1e-8:
        raise ValueError("Require real DC and coverage through symbol Nyquist.")
    delay=-np.polyfit(f,np.unwrap(np.angle(h)),1)[0]/(2*np.pi)
    if delay<0 or delay>112*s*dt:
        raise ValueError("Check polarity, sweep resolution and delay window.")
    hz=np.fft.rfftfreq(256*s,dt)
    phase=2j*np.pi*delay
    # Remove the fitted phase ramp before interpolation. Leave four UI
    # ahead of the physical arrival for the finite-bandwidth precursor.
    spectrum=np.interp(hz,f,h*np.exp(phase*f),right=0j)*np.exp(-phase*hz)
    normalized=hz/min(hz[-1],f[-1])
    spectrum*=.5+.5*np.cos(np.pi*np.clip((normalized-.8)/.2,0,1))
    time=np.roll(np.fft.irfft(spectrum),4*s)
    # Reserve the final four UI for cascaded endpoint filters. The Init
    # response has fixed length while streaming keeps filter history.
    stop=124*s
    lost=float(np.linalg.norm(time[stop:])/max(1e-30,np.linalg.norm(time)))
    return time[:stop],dict(guard_ps=4*s*dt*1e12,fitted_delay_ps=float(delay*1e12),
                             discarded_norm_fraction=lost)


def run(spec, tx, rx, out=None):
    """Both devices must return Init filters. RX Init-only requires Init-only TX."""
    s = spec["samples_per_ui"]
    block = spec["block_ui"]
    rate, noise, drive = [float(spec[k]) for k in ("rate_mtps","noise_rms_V","level_V")]
    if (type(s)!=int or not 2<=s<=128 or type(block)!=int or not 1<=block<=256
            or not 1<=rate<=1e6 or not 0<noise<100 or not 0<drive<100):
        raise ValueError("Check sample count, block length, rate, noise or level")
    ui = 1e-6/rate
    dt = ui/s
    pattern = spec["bits"]
    if not isinstance(pattern,str) or not 2<=len(pattern)<=2048 or set(pattern)!={"0","1"}:
        raise ValueError("Use a binary sequence containing both levels")
    bits = np.array([int(b)*2-1 for b in pattern])
    info=None
    if isinstance(spec["channel"],dict):
        raw,info=_from_network(spec["channel"],dt,s)
    else:
        raw = np.asarray(spec["channel"],float)
    if raw.ndim!=1 or not 1<=len(raw)<=128*s or not np.isfinite(raw).all() or not np.any(raw):
        raise ValueError("Provide nonzero discrete channel weights spanning at most 128 UI")
    channel = np.pad(raw,(0,128*s-len(raw)))
    if tx.getwave and not rx.getwave:
        raise ValueError("Dual TX requires dual RX")
    if tx is rx:
        raise ValueError("Use distinct models")
    with ExitStack() as stack:
        h = channel.copy()
        for model in (tx,rx):
            v = model.init(h.copy(),dt,ui)
            stack.callback(model.close)
            h = _checked(v,channel.shape)
            if model is tx:
                tx_response = h.copy()
        pulse = np.convolve(h,np.ones(s))*drive
        best = None
        for phase in range(s):
            taps = pulse[phase::s]
            cursor = int(np.argmax(taps))
            main = taps[cursor]
            isi = np.delete(taps,cursor)
            clearance = main-abs(isi).sum()
            key = (clearance,-abs(phase-s//2))
            if best is None or key>best[0]:
                best = key,main,isi,cursor*s+phase
        key,main,isi,delay = best
        if main<=0:
            raise ValueError("Require positive channel polarity")
        ber,sigma = statistical._probability(main,isi,np.array([-1.,1.]),noise,8)
        stimulus = np.repeat(np.r_[bits,np.zeros(129)],s)*drive
        def stream(device,wave):
            size = block*s
            return np.concatenate([_checked(device.wave(b),b.shape)
                                   for b in (wave[i:i+size] for i in range(0,len(wave),size))])
        if tx.getwave:
            y = fftconvolve(stream(tx,stimulus),channel)
        else:
            y = fftconvolve(stimulus,tx_response if rx.getwave else h)
        y = y[:len(stimulus)]
        if rx.getwave:
            y = stream(rx,y)
        prediction = fftconvolve(stimulus,h)[:len(y)]
    decision = y[delay+np.arange(len(bits))*s]
    warnings = ["Fixed Init-derived phase. BER assumes independent NRZ symbols, eight exact ISI taps, Gaussian remainder and noise.",
                "Finite 128 UI impulse and zero initial conditions. No jitter, clock recovery in decisions or DDR compliance."]
    if abs(h[-s:]).sum()>1e-6*abs(h).sum():
        warnings.append("Impulse tail reaches the simulation window. Check truncation.")
    r = dict(headline=f"{2*key[0]:.4g} V worst-pattern opening",opening_V=float(2*key[0]),
             sample_delay_ps=float(delay*dt*1e12),estimated_ber=float(ber),effective_noise_V=float(sigma),
             errors=int(np.count_nonzero(bits*decision<=0)),bit_count=len(bits),
             max_wave_difference_V=float(abs(y-prediction).max()),warnings=warnings,
             rx_clocks_s=getattr(rx,"clocks",[]),assumptions=spec)
    if info:
        r["network"]=info
        warnings.append("SDD21 with other ports matched, cosine taper over the last 20% of usable bandwidth. Sample delay includes four UI of guard time.")
        if info["discarded_norm_fraction"]>.01:
            warnings.append("Significant impulse energy outside the retained window. Check time aliasing and sweep resolution.")
    if out:
        root = Path(out)
        root.mkdir(parents=True,exist_ok=True)
        time = np.arange(len(y))*dt*1e12
        circuit._write(root/"transient.csv",dict(time_ps=time,drive_V=stimulus,output_V=y,init_V=prediction))
        circuit._write(root/"impulse.csv",dict(time_ps=time[:len(h)],channel=channel,tx=tx_response,rx=h))
        n = min(len(y),delay+len(bits)*s+s)
        report.render(root/"report.html","AMI single-lane analysis",r,[
            dict(name="Output",x=time[:n],xunit="ps",yunit="V",lines={"Wave":y[:n],"Init":prediction[:n]}),
            dict(name="Sampled decisions",x=np.arange(len(bits)),xunit="bit",yunit="V",lines={"Decision":decision})])
    return r


def solve(spec,out=None):
    if set(spec)-{"tx","rx","samples_per_ui","block_ui","rate_mtps","noise_rms_V","level_V","bits","channel"}:
        raise ValueError("Only built-in AMI presets allowed in JSON")
    return run(spec,FIR(spec["tx"]),FIR(spec["rx"]),out)
