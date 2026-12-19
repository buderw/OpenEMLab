"""Backend selection for complex sparse wave sweeps."""
import numpy as np
from scipy.sparse.linalg import splu


def solve(a,b,backend="cpu"):
    if backend=="cpu":
        return splu(a.tocsc()).solve(b)
    if backend!="cuda":
        raise ValueError("Choose cpu or cuda for the sparse solver.")
    try:
        import cupy as cp
        from cupyx.scipy.sparse import csr_matrix
        from cupyx.scipy.sparse.linalg import spsolve
        if cp.cuda.runtime.getDeviceCount()<1:
            raise ValueError("No CUDA device available.")
        system=a.tocsr()
        system.sum_duplicates()
        system.sort_indices()
        device=csr_matrix(system)
        rhs=cp.asarray(b)
        if rhs.ndim==1:
            x=cp.asnumpy(spsolve(device,rhs))
        else:
            x=np.column_stack([cp.asnumpy(spsolve(device,cp.ascontiguousarray(col))) for col in rhs.T])
    except Exception as exc:
        raise ValueError(f"CUDA sparse solve failed. Check CuPy, CUDA runtime and available memory. {exc}") from exc
    residual=np.linalg.norm(a@x-b,axis=0)
    if not np.isfinite(x).all() or np.any(residual>1e-8*np.maximum(1e-12,np.linalg.norm(b,axis=0))):
        raise ValueError("CUDA result failed the host residual check.")
    return x
