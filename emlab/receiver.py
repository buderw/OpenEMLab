"""Sampled decision feedback on a periodic NRZ channel with independent validation."""
from itertools import product
import csv
from pathlib import Path
import numpy as np
from scipy.signal import max_len_seq
from . import report
from .timing import response,crossing


def sequence(order,seed):
    if type(order)!=int or not 5<=order<=11 or type(seed)!=int or not 0<seed<2**order:
        raise ValueError("Use PRBS order 5..11 and a nonzero integer seed fitting the register.")
    return max_len_seq(order,state=[(seed>>i)&1 for i in range(order)])[0].astype(float)


def margins(samples,bits,taps):
    """All candidate tap sets and phase offsets in parallel, one bit at a time."""
    samples=np.asarray(samples)
    n=len(bits)
    state=np.zeros((len(taps),samples.shape[1],taps.shape[1]))
    lowest=np.full(state.shape[:2],np.inf)
    errors=np.zeros(state.shape[:2],int)
    for index in range(2*n):
        k=index%n
        level=samples[k]-np.einsum("ijt,it->ij",state,taps)
        if index>=n:
            signed=level*(2*bits[k]-1)
            lowest=np.minimum(lowest,signed)
            errors+=signed<=0
        state[:,:,1:]=state[:,:,:-1].copy()
        state[:,:,0]=np.where(level>0,1.,-1.)
    return lowest,errors


def solve(spec,out=None):
    rate=float(spec["rate_mtps"])
    rise=float(spec["rise_ps"])
    spui=spec.get("samples_per_ui",128)
    axes=spec["taps"]
    if not (0<rate<1e7 and 0<rise<1e6 and type(spui)==int and 32<=spui<=512):
        raise ValueError("Check rate, edge and sample count.")
    if not 1<=len(axes)<=4 or not all(isinstance(a,list) and 0 in a for a in axes):
        raise ValueError("Specify one to four tap grids each including zero.")
    if np.prod([len(x) for x in axes],dtype=float)>256:
        raise ValueError("At most 256 tap combinations.")
    taps=np.asarray(list(product(*axes)),float)
    if not np.isfinite(taps).all() or abs(taps).max()>1:
        raise ValueError("Tap magnitudes must not exceed one normalized unit.")
    baseline=int(np.flatnonzero((taps==0).all(axis=1))[0])
    ui=1e6/rate
    phases=np.linspace(-.45,.45,37)*ui
    cache={}
    warnings=set()
    path=spec["path"]
    if "aggressors" in path:
        raise ValueError("Use a single path for receiver training.")
    strobe,estimate=response(path,np.array([1.,0.]),ui,rise,spui,warnings,cache)
    origin=crossing(strobe,estimate,ui/spui,spui)+ui/2
    def run(cfg,choices):
        bits=sequence(cfg["order"],cfg["seed"])
        wave,_=response(path,bits,ui,rise,spui,warnings,cache)
        loc=(origin+phases[None,:])/ui*spui+np.arange(len(bits))[:,None]*spui
        sampled=np.interp(loc,np.arange(len(wave)),wave,period=len(wave))
        return margins(sampled,bits,choices)
    train,errors=run(spec["train"],taps)
    # Prefer fewer errors, then higher worst decision distance and lower tap effort.
    i,j=min(np.ndindex(train.shape),key=lambda ij:(errors[ij],-train[ij],np.linalg.norm(taps[ij[0]]),abs(phases[ij[1]])))
    j0=int(train[baseline].argmax())
    if spec["validate"]["order"]<=spec["train"]["order"]:
        raise ValueError("Validate on a longer pattern than training.")
    check,mistakes=run(spec["validate"],taps[[baseline,i]])
    result=dict(taps=taps[i].tolist(),phase_ps=float(phases[j]),training_margin=float(train[i,j]),
                validation_margin=float(check[1,j]),validation_errors=int(mistakes[1,j]),
                baseline_phase_ps=float(phases[j0]),baseline_margin=float(check[0,j0]),
                validation_bits=2**spec["validate"]["order"]-1,
                assumptions=spec,warnings=sorted(warnings)+["One warmup period, hard decisions, no clock recovery, jitter or random noise. Finite-pattern errors are not a BER prediction."])
    if out is not None:
        charts=[dict(name="Worst decision margin on the validation pattern",x=phases,xunit="ps",yunit="normalized",
                     lines={"unassisted":check[0],"selected taps":check[1]}),
                dict(name="Validation errors",x=phases,xunit="ps",yunit="bits",
                     lines={"unassisted":mistakes[0],"selected taps":mistakes[1]})]
        report.render(Path(out)/"report.html","Receiver tap selection",result,charts)
        with (Path(out)/"sweep.csv").open("w",newline="") as stream:
            w=csv.writer(stream)
            w.writerow(["phase_ps","raw_margin","equalized_margin","raw_errors","equalized_errors"])
            w.writerows(zip(phases,*check,*mistakes))
    return result
