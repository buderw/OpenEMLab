"""Single-tone harmonic balance and linearized periodic sideband response."""
from pathlib import Path
import numpy as np
from . import circuit, report


def _ports(setting,pin):
    import skrf
    path=Path(setting["file"])
    if path.suffix.lower() not in {f".s{i}p" for i in range(1,17)}:
        raise ValueError("Use an S-parameter file with 1 to 16 ports.")
    net=skrf.Network(str(path))
    ports=setting["nodes"]
    if len(ports)!=net.nports or any(p not in pin or p=="0" for p in ports):
        raise ValueError("Map each network port to a non-ground circuit node.")
    f=net.f
    if len(f)<2 or f[0]!=0 or not np.isfinite(f).all() or np.any(np.diff(f)<=0):
        raise ValueError("N-port frequencies must increase from DC.")
    if not np.all(net.z0==net.z0[0,0]) or net.z0[0,0].imag or net.z0[0,0].real<=0:
        raise ValueError("Use a common real positive reference.")
    if not np.isfinite(net.s).all() or np.max(abs(net.s[0].imag))>1e-10:
        raise ValueError("Expected finite S-parameters and real DC.")
    if np.linalg.svd(net.s,compute_uv=False).max()>1.000001:
        raise ValueError("Passive N-port required.")
    m=np.array([pin[p] for p in ports])
    eye=np.eye(net.nports)

    def stamp(hz):
        if abs(hz)>f[-1]:
            raise ValueError("N-port data must cover all harmonics and sidebands.")
        i=max(1,np.searchsorted(f,abs(hz)))
        w=(abs(hz)-f[i-1])/(f[i]-f[i-1])
        s=(1-w)*net.s[i-1]+w*net.s[i]
        if np.linalg.svd(eye+s,compute_uv=False).min()<1e-10:
            raise ValueError("Singular N-port admittance.")
        y=np.linalg.solve(eye+s,eye-s)/net.z0[0,0].real
        return m.T@(y.conj() if hz<0 else y)@m
    return stamp


def _solve(matrix,rhs):
    try:
        x=np.linalg.solve(matrix,rhs.ravel())
    except np.linalg.LinAlgError as exc:
        raise ValueError("Singular harmonic system. Check DC paths and resonances.") from exc
    if not np.isfinite(x).all():
        raise ValueError("Nonfinite harmonic solution.")
    return x.reshape(rhs.shape)


def solve(spec,out=None):
    _,_,_,probe,g,c,bias,excitation,sources,_,d,_,pin=circuit._stamp(spec)
    h=spec["harmonics"]
    f=spec["fundamental_hz"]
    n=len(bias)
    if type(h)!=int or not 1<=h<=48 or (2*h+1)*n>640:
        raise ValueError("Use 1 to 48 harmonics and at most 640 Fourier unknowns.")
    if type(f) not in (int,float) or not 0<f<np.inf or sources or not excitation.any():
        raise ValueError("Use a positive fundamental and AC drive without PWL sources.")
    port=_ports(spec["network"],pin) if "network" in spec else None
    k=np.arange(-h,h+1)
    count=len(k)
    samples=8*count
    phase=2*np.pi*np.arange(samples)/samples
    basis=np.exp(1j*np.outer(phase,k))
    project=basis.conj().T/samples
    rhs=np.zeros((count,n),complex)
    rhs[h]=bias
    rhs[h+1]=excitation/2
    rhs[h-1]=excitation.conj()/2

    def linear(offset):
        a=np.zeros((count,n,count,n),complex)
        for i,hz in enumerate(k*f+offset):
            a[i,:,i,:]=g+2j*np.pi*hz*c
            if port:
                a[i,:,i,:]+=port(hz)
        return a.reshape(count*n,count*n)

    matrix=linear(0)
    x=np.zeros_like(rhs)
    for iteration in range(100):
        voltage=(basis@(x@d.T)).real
        if np.any(voltage>2):
            raise ValueError("Diode forward voltage outside numerical range.")
        ed=circuit._IS*np.exp(voltage/circuit._VT)
        residual=rhs-(matrix@x.ravel()).reshape(x.shape)-(project@(ed-circuit._IS))@d
        # Each diode contributes a convolution of its periodic incremental
        # conductance with the terminal voltage spectrum.
        slopes=np.fft.fft(ed/circuit._VT,axis=0)/samples
        blocks=(slopes@np.array([np.outer(v,v) for v in d]).reshape(len(d),n*n)).reshape(samples,n,n)
        jac=blocks[k[:,None]-k].transpose(0,2,1,3).reshape(matrix.shape)
        dx=_solve(matrix+jac,residual)
        if np.max(abs(dx))<1e-11*(1+np.max(abs(x))) and np.max(abs(residual))<1e-9:
            break
        step=np.max((basis@(dx@d.T)).real,initial=0)
        x+=dx/max(1,step/.08)
    else:
        raise ValueError("Harmonic balance did not converge. Reduce drive or refine harmonics.")

    output=x@probe
    peak=output[h:].copy()
    peak[1:]*=2
    trace=(basis@output).real
    result=dict(headline=f"{abs(peak[1]):.5g} V fundamental peak",iterations=iteration+1,
                dc_V=float(peak[0].real),fundamental_peak_V=float(abs(peak[1])),
                residual_max=float(np.max(abs(residual))),peak_real_V=peak.real.tolist(),
                peak_imag_V=peak.imag.tolist(),assumptions=spec,
                warnings=["Single pump with ideal circuit devices. Increase harmonic order to verify truncation error."])
    if port:
        result["warnings"].append("Ground-referenced ports with linear interpolation of complex S. Check frequency resolution and reference planes.")
    if h>1 and abs(peak[1])>1e-14:
        result["thd_percent"]=float(100*np.linalg.norm(peak[2:])/abs(peak[1]))
    charts=[dict(name="Probe over one cycle",x=phase/(2*np.pi),xunit="cycles",yunit="V",lines={"Voltage":trace}),
            dict(name="Harmonic peak amplitude",x=k[h:],xunit="order",yunit="V",lines={"Magnitude":abs(peak)})]
    if "sideband" in spec:
        opt=spec["sideband"]
        offset=opt["offset_hz"]
        if type(offset) not in (float,int) or not 0<offset<f/2:
            raise ValueError("Use an offset between zero and half the fundamental.")
        terminals=opt["inject"]
        if len(terminals)!=2 or any(p not in pin for p in terminals) or terminals[0]==terminals[1]:
            raise ValueError("Specify two different injection nodes.")
        small=np.zeros_like(rhs)
        small[h]=pin[terminals[0]]-pin[terminals[1]]
        z=_solve(linear(offset)+jac,small)@probe
        result["sidebands"]=dict(frequency_hz=(offset+k*f).tolist(),real_ohm=z.real.tolist(),imag_ohm=z.imag.tolist())
        charts.append(dict(name="Small-signal transimpedance",x=offset+k*f,xunit="Hz",yunit="ohm",lines={"Magnitude":abs(z)}))
    if out:
        root=Path(out)
        root.mkdir(parents=True,exist_ok=True)
        circuit._write(root/"sweep.csv",dict(frequency_hz=k[h:]*f,real_V=peak.real,imag_V=peak.imag))
        if "sidebands" in result:
            circuit._write(root/"sidebands.csv",result["sidebands"])
        report.render(root/"report.html","Harmonic balance",result,charts)
    return result
