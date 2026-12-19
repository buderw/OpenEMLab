"""Single-pulse statistical NRZ and Gray-coded PAM4 receiver screen."""
import numpy as np
from scipy.special import ndtr
from . import report, timing
from .dc import _positive


def _probability(main,isi,levels,noise,paths,actual=None):
    # Enumerate the largest independent interferers. Preserve variance in the rest.
    order = np.argsort(-abs(isi))
    strongest = isi[order[:paths]]
    tail = isi[order[paths:]]
    sigma = np.sqrt(noise**2+np.mean(levels**2)*np.dot(tail,tail))
    offsets = np.zeros(1)
    for tap in strongest:
        offsets = (offsets[:,None]+tap*levels).ravel()
    edges = (levels[1:]+levels[:-1])*main/2
    gray = [0,1] if len(levels)==2 else [0,1,3,2]
    error = 0.
    for i,level in enumerate(levels):
        # Evaluate both tails directly to avoid cancellation at low error rates.
        mean = (main if actual is None else actual)*level+offsets
        for j,code in enumerate(gray):
            if i==j:
                continue
            if j<i:
                p = ndtr((edges[j]-mean)/sigma)
                if j:
                    p -= ndtr((edges[j-1]-mean)/sigma)
            else:
                p = ndtr((mean-edges[j-1])/sigma)
                if j<len(edges):
                    p -= ndtr((mean-edges[j])/sigma)
            error += float(np.mean(p))*(gray[i]^code).bit_count()
    return error/(len(levels)*np.log2(len(levels))),float(sigma)


def solve(spec,out=None):
    mode=spec["modulation"]
    if mode not in ("NRZ","PAM4"):
        raise ValueError("Choose NRZ or PAM4")
    levels=np.linspace(-1,1,2 if mode=="NRZ" else 4)
    ui=1000*(1 if mode=="NRZ" else 2)/_positive(spec["line_Gbps"],"raw lane rate")
    rise=_positive(spec["rise_ps"],"edge")
    noise=_positive(spec["noise_rms"],"input noise")
    jitter=float(spec.get("jitter_rms_ps",0))
    paths=spec.get("exact_taps",4)
    if type(paths)!=int or not 0<=paths<=(10 if mode=="NRZ" else 5) or not 0<=jitter<=.15*ui:
        raise ValueError("Check exact tap count or jitter (maximum 0.15 UI)")
    spui=128
    n=256
    path=spec["path"]
    if path.get("fall_ps",rise)!=rise or "aggressors" in path:
        raise ValueError("Use one linear path with matched rise and fall")
    bits=np.zeros(n)
    bits[0]=1
    warnings=set()
    cache={}
    pulse,delay=timing.response(path,bits,ui,rise,spui,warnings,cache)
    base,_=timing.response(path,np.zeros(n),ui,rise,spui,warnings,cache)
    pulse=(pulse-base)/2
    fft=np.fft.rfft(pulse)
    freq=np.fft.rfftfreq(len(pulse),ui*1e-12/spui)
    if jitter:
        nodes,weights=np.polynomial.hermite.hermgauss(9)
        nodes*=jitter*np.sqrt(2)
        weights/=np.sqrt(np.pi)
    else:
        nodes,weights=[0.],[1.]
    phase=np.linspace(-.5,.5,65)
    configs=spec["receivers"]
    if not 1<=len(configs)<=12:
        raise ValueError("Use 1..12 receiver configurations")
    results={}
    curves={}
    pulses={}
    t=np.arange(-3*spui,8*spui)/spui
    for cfg in configs:
        name=cfg["name"]
        if not name or name in results:
            raise ValueError("Use unique receiver names")
        fir=np.asarray(cfg.get("tx_ffe",[1.]),float)
        precursor=cfg.get("precursors",0)
        feedback=cfg.get("dfe_taps",0)
        if (fir.ndim!=1 or not 1<=len(fir)<=16 or type(precursor)!=int or not 0<=precursor<len(fir)
                or type(feedback)!=int or not 0<=feedback<=16 or not np.isfinite(fir).all()
                or abs(fir).sum()>1.0000001 or fir[precursor]<=0):
            raise ValueError("Check FIR tap indices, main tap and unit absolute TX swing budget")
        gain=np.ones(len(freq),complex)
        if "ctle" in cfg:
            ctle=cfg["ctle"]
            z=_positive(ctle["zero_hz"],"zero")
            p=_positive(ctle["pole_hz"],"pole")
            roll=_positive(ctle["rolloff_hz"],"rolloff")
            gain=(1+1j*freq/z)/((1+1j*freq/p)*(1+1j*freq/roll))
        filtered=np.fft.irfft(fft*gain,n=len(pulse))
        response=sum(w*np.roll(filtered,spui*(i-precursor)) for i,w in enumerate(fir))
        def sample(ui_offset):
            at=(delay/ui+ui_offset)*spui
            return np.interp(at,np.arange(len(response)),response,period=len(response))
        pulses[name]=sample(t)
        def taps(offset):
            # Index 0 is the desired symbol, followed by postcursors then wrapped precursors.
            pos=(delay/ui+.5+offset)*spui
            i=int(np.floor(pos))
            indices=(i+np.arange(n)*spui)%len(response)
            return response[indices]*(1-(pos-i))+response[(indices+1)%len(response)]*(pos-i)
        errors=[]
        phases=[]
        for offset in phase:
            nominal=taps(offset)
            dfe=nominal[1:1+feedback].copy()
            summed=0.
            for dt,weight in zip(nodes,weights):
                coeff=taps(offset+dt/ui)
                coeff[1:1+feedback]-=dfe
                if nominal[0]<=0:
                    probability=.5
                else:
                    # Fixed thresholds at nominal gain. Jitter changes amplitude at the sample.
                    probability,_=_probability(nominal[0],coeff[1:],levels,noise,paths,
                                               actual=coeff[0])
                summed+=weight*probability
            errors.append(float(summed))
            phases.append((nominal,dfe))
        best=min(range(len(errors)),key=lambda j:(errors[j],-phases[j][0][0],abs(phase[j])))
        coeff,dfe=phases[best]
        if coeff[0]<=0:
            raise ValueError("No positive main cursor found in the sampling window")
        results[name]=dict(estimated_ber=errors[best],phase_ps=float(phase[best]*ui),
                           main=float(coeff[0]),ideal_dfe=dfe.tolist(),
                           residual_isi_rms=float(np.linalg.norm(coeff[1+feedback:])*np.sqrt(np.mean(levels**2))))
        curves[name]=np.maximum(errors,1e-30)
    winner=min(results,key=lambda name:results[name]["estimated_ber"])
    result=dict(headline=f"{winner} lowest estimated BER",best=winner,UI_ps=ui,receivers=results,
                phases_ps=(phase*ui).tolist(),log10_ber={k:np.log10(v).tolist() for k,v in curves.items()},
                warnings=sorted(warnings)+["Independent symbols, finite periodic pulse, Gaussian tail approximation and ideal prior decisions. Noise specified after CTLE. Plot floor 1e-30. Zero can reflect numerical underflow."])
    if out:
        report.render(out/"report.html","Statistical receiver",result,[
            dict(name="Filtered single pulse",x=t,xunit="UI",yunit="normalized",lines=pulses),
            dict(name="Estimated log10 BER",x=phase*ui,xunit="ps",yunit="log10 BER",
                 lines={k:np.log10(v) for k,v in curves.items()})])
    return result
