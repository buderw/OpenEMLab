"""Optional MKL PARDISO solve using PyPardiso's real unsymmetric interface."""
import numpy as np
from scipy.sparse import bmat


def solve(matrix, rhs):
    try:
        from pypardiso import PyPardisoSolver
    except (ImportError, OSError) as exc:
        raise ValueError("Install pypardiso with MKL to select factorization=pardiso.") from exc
    a,b = matrix.real, matrix.imag
    system = bmat([[a,-b],[b,a]], format="csr", dtype=np.float64)
    system.eliminate_zeros()
    system.sort_indices()
    if system.nnz >= 2**31 or system.shape[0] >= 2**31:
        raise ValueError("Real PARDISO block exceeds 32-bit indexing.")
    load = np.asfortranarray(np.vstack((rhs.real,rhs.imag)), dtype=np.float64)
    solver = PyPardisoSolver(mtype=11)
    try:
        x = solver.solve(system,load)
        factor_nnz = int(solver.get_iparm(18))
    finally:
        solver.free_memory(everything=True)
    n = matrix.shape[0]
    return x[:n]+1j*x[n:], max(factor_nnz,0)
