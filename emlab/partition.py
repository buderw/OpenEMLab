"""Two subdomains with exact interface condensation for complex Maxwell systems."""
import numpy as np
from scipy.sparse.linalg import splu


def solve(matrix,rhs,x):
    """Keep terminal variables and a one-sided separator in the Schur system."""
    n=len(x)
    left=x<np.median(x)
    a,b=np.flatnonzero(left),np.flatnonzero(~left)
    # Every structural coupling from the left to the right touches this set.
    edges=matrix[a][:,b].tocoo()
    sep=b[np.unique(edges.col)]
    interface=np.r_[sep,np.arange(n,matrix.shape[0])]
    b=np.setdiff1d(b,sep)
    if not len(a) or not len(b) or len(interface)>1500:
        raise ValueError("Use a longer cutout or a smaller cross section for partitioning.")
    schur=matrix[interface][:,interface].toarray()
    reduced=rhs[interface].copy()
    parts=[]
    count=schur.size
    for ids in (a,b):
        local=matrix[ids][:,ids].tocsc()
        factor=splu(local,permc_spec="MMD_AT_PLUS_A")
        count+=factor.nnz
        coupling=matrix[ids][:,interface].tocsc()
        reverse=matrix[interface][:,ids]
        reduced-=reverse@factor.solve(rhs[ids])
        # Bound temporary dense work even when the subdomain is long.
        for start in range(0,len(interface),16):
            block=slice(start,start+16)
            schur[:,block]-=reverse@factor.solve(coupling[:,block].toarray())
        parts.append((ids,factor,coupling))
    solution=np.empty_like(rhs)
    solution[interface]=np.linalg.solve(schur,reduced)
    for ids,factor,coupling in parts:
        solution[ids]=factor.solve(rhs[ids]-coupling@solution[interface])
    return solution,count,len(interface)
