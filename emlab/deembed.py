"""Remove characterized four-port launches using internal incident and reflected waves."""
import numpy as np
from .network import read_info


def _solve(a,b,label):
    sigma=np.linalg.svd(a,compute_uv=False)
    gain=1/np.maximum(sigma[:,-1],1e-300)
    if np.any(gain>1e6) or np.any(gain*sigma[:,0]>1e6):
        raise ValueError("Unobservable or ill-conditioned "+label+". Check transmission and port order.")
    return np.linalg.solve(a,b),float(gain.max())


def remove(measured,left=None,right=None):
    """Left and right described in physical order, from the near end to the far end."""
    n=len(measured)
    direct=np.zeros((n,4,4),complex)
    reverse=direct.copy()
    forward=direct.copy()
    internal=direct.copy()
    for fixture,exterior,interior in [(left,slice(0,2),slice(2,4)),(right,slice(2,4),slice(0,2))]:
        if fixture is None:
            forward[:,exterior,exterior]=reverse[:,exterior,exterior]=np.eye(2)
            continue
        direct[:,exterior,exterior]=fixture[:,exterior,exterior]
        reverse[:,exterior,exterior]=fixture[:,exterior,interior]
        forward[:,exterior,exterior]=fixture[:,interior,exterior]
        internal[:,exterior,exterior]=fixture[:,interior,interior]
    reflected,g1=_solve(reverse,measured-direct,"fixture transmission")
    incoming=forward+internal@reflected
    transposed,g2=_solve(incoming.swapaxes(1,2),reflected.swapaxes(1,2),"internal drive")
    return transposed.swapaxes(1,2),g1*g2


def solve(spec):
    z0=spec.get("z0_ohm",50)
    f=None
    inputs={}
    matrices={}
    for key in ("measured","left","right"):
        if key not in spec:
            continue
        item=spec[key]
        hz,s,_,info=read_info(item["file"],item.get("order"),z0)
        if f is None:
            f=hz
        if not np.array_equal(hz,f):
            raise ValueError("Fixture and measured grids must match.")
        inputs[key]=dict(file=item["file"],ports=info)
        matrices[key]=s
    if "measured" not in matrices or len(matrices)<2:
        raise ValueError("Specify measured and at least one known fixture.")
    dut,gain=remove(**matrices)
    warnings=["Known four-port fixtures only. Verify their orientation and reference planes. De-embedding can amplify measurement noise."]
    if gain>10:
        warnings.append("High inverse gain. Inspect transmission nulls and measurement uncertainty.")
    return dict(frequency_hz=f.tolist(),s_real=dut.real.tolist(),s_imag=dut.imag.tolist(),
                z0_ohm=z0,fixtures=inputs,inverse_gain_product=gain,warnings=warnings)
