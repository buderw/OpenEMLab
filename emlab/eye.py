"""Deterministic sampling masks and finite-pattern statistical eye estimates."""
import numpy as np
from scipy.special import ndtr


def _number(config, key, default=None):
    x=config.get(key,default)
    if type(x) not in (int,float) or not np.isfinite(x):
        raise ValueError(f"Specify finite {key}.")
    return float(x)


def mask(config, t, eye, bits):
    """Require all high and low trajectories to clear a rectangular aperture."""
    if not isinstance(config,dict) or set(config)!={"left_ps","right_ps","low","high"}:
        raise ValueError("eye_mask needs left_ps, right_ps, low and high.")
    a,b,lo,hi=[_number(config,k) for k in ("left_ps","right_ps","low","high")]
    if not t[0]<=a<=0<=b<=t[-1] or a==b or not lo<hi:
        raise ValueError("Use a nonempty eye_mask containing phase zero within +/- one UI with low < high.")
    # Include the exact endpoints, even if they occur between sample positions.
    grid=np.unique(np.r_[t,a,b])
    p=np.interp(grid,t,np.arange(len(t)))
    k=np.minimum(p.astype(int),len(t)-2)
    y=eye[:,k]+(p-k)*(eye[:,k+1]-eye[:,k])
    margin=np.where(bits[:,None]==1,y-hi,lo-y)
    region=(grid>=a)&(grid<=b)
    minimum=margin[:,region].min(axis=1)
    failed=int((minimum<=0).sum())
    result=dict(passed=failed==0,violating_bits=failed,checked_bits=len(bits),
                min_vertical_margin=float(minimum.min()),worst_bit_index=int(minimum.argmin()))
    def clearance(side):
        offsets=grid[side]
        values=margin[:,side]
        invalid=values<=0
        if not invalid.any():
            return float(abs(offsets[-1]-offsets[0])),True
        rows=np.flatnonzero(invalid.any(axis=1))
        first=invalid[rows].argmax(axis=1)
        v0,v1=values[rows,first-1],values[rows,first]
        level=offsets[first-1]+(offsets[first]-offsets[first-1])*v0/(v0-v1)
        return float(abs(level-offsets[0]).min()),False
    if not failed:
        left,lclip=clearance(np.flatnonzero(grid<=a)[::-1])
        right,rclip=clearance(np.flatnonzero(grid>=b))
        result.update(left_slack_ps=left,right_slack_ps=right,left_clipped=lclip,right_clipped=rclip)
    return result,dict(time_ps=[a,b],high=[hi,hi],low=[lo,lo])


def statistics(config,t,eye,bits):
    """Average Gaussian decision-error tails over pattern and sampled timing offset."""
    if not isinstance(config,dict) or set(config)-{"noise_rms","jitter_rms_ps","target_ber"}:
        raise ValueError("statistics accepts noise_rms, jitter_rms_ps and target_ber.")
    noise=_number(config,"noise_rms")
    jitter=_number(config,"jitter_rms_ps",0)
    target=_number(config,"target_ber",1e-6)
    ui=t[-1]
    if noise<=0 or not 0<=jitter<=ui/16 or not 1e-12<=target<=.1:
        raise ValueError("Use positive noise_rms, jitter_rms_ps from zero to UI/16 and target_ber from 1e-12 to 0.1.")
    mid=len(t)//2
    stride=max(1,int(np.ceil(mid/64)))
    steps=mid//(2*stride)
    indices=mid+stride*np.arange(-steps,steps+1)
    phase=t[indices]
    levels=np.linspace(-1,1,41)
    sign=2*bits[:,None]-1
    # Evaluate tails directly for both bit polarities. Complementary probabilities
    # formed as 1-CDF lose precision at low BER.
    if jitter:
        boundaries=(t[:-1]+t[1:])/2
        z=(boundaries[None,:]-phase[:,None])/jitter
        cdf=ndtr(-abs(z))
        weights=np.abs(np.diff(cdf,axis=1))
        weights=np.pad(weights,((0,0),(1,1)))
        weights[np.arange(len(indices)),indices]=1-2*ndtr(-.5*(t[1]-t[0])/jitter)
        weights/=weights.sum(axis=1,keepdims=True)
    else:
        eye=eye[:,indices]
    error=np.array([ndtr(sign*(v-eye)/noise).mean(axis=0) for v in levels])
    ber=error@weights.T if jitter else error
    zero=len(levels)//2
    center=len(phase)//2
    passed=ber<=target
    # Contours bound the contiguous accepted region around the zero decision level.
    below=np.logical_and.accumulate(passed[zero::-1],axis=0).sum(axis=0)
    above=np.logical_and.accumulate(passed[zero:],axis=0).sum(axis=0)
    low=levels[zero-np.maximum(0,below-1)]
    high=levels[zero+np.maximum(0,above-1)]
    best=np.unravel_index(ber.argmin(),ber.shape)
    result=dict(target_ber=target,estimated_ber=float(ber[zero,center]),
                target_met=bool(passed[zero,center]),minimum_sampled_ber=float(ber[best]),
                best_threshold=float(levels[best[0]]),best_phase_ps=float(phase[best[1]]),
                contour_height_at_sample=float(high[center]-low[center]))
    curves=dict(phase_ps=phase.tolist(),thresholds=levels.tolist(),ber=ber.tolist(),
                bathtub_log10=np.log10(np.maximum(ber[zero],1e-15)).tolist(),
                target_ber=target,contour_low=low.tolist(),contour_high=high.tolist(),
                contour_open=passed[zero].tolist())
    return result,curves
