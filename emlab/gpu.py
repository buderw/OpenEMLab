"""Optional CUDA 12 direct solver. One reusable symbolic plan per sweep."""
import numpy as np


class Direct:
    def __init__(self):
        self.solver = None
        self.plans = 0
        self.peak_bytes = 0

    def close(self):
        if self.solver is not None:
            solver, self.solver = self.solver, None
            solver.free()
            self.device = self.rhs = None

    def solve(self, matrix, rhs):
        import cupy as cp
        from cupyx.scipy.sparse import csr_matrix
        from nvmath.sparse.advanced import DirectSolver

        a = matrix.tocsr()
        a.sum_duplicates()
        a.sort_indices()
        # The terminal excitations are constant throughout a cutout sweep.
        if self.solver is not None and (
                not np.array_equal(a.indptr, self.rows)
                or not np.array_equal(a.indices, self.cols)):
            self.close()
        if self.solver is None:
            reserve = 256 * 1024**2
            free = cp.cuda.runtime.memGetInfo()[0]
            if free < reserve + 3*rhs.nbytes + a.data.nbytes + a.indices.nbytes + a.indptr.nbytes:
                raise MemoryError("Insufficient free CUDA memory for the matrix and port drives.")
            self.rows, self.cols = a.indptr, a.indices
            self.device = csr_matrix(a)
            self.rhs = cp.asarray(rhs, order="F")
            self.solver = DirectSolver(self.device, self.rhs)
            self.solver.plan()
            self.plans += 1
            peak = int(self.solver.plan_info.memory_estimates.peak_device_memory)
            self.peak_bytes = max(peak, self.peak_bytes)
            if peak + reserve + rhs.nbytes > cp.cuda.runtime.memGetInfo()[0]:
                raise MemoryError("cuDSS peak estimate exceeds available CUDA memory with reserve.")
        else:
            self.device.data.set(a.data)
        self.solver.factorize()
        x = cp.asnumpy(self.solver.solve())
        return x, int(self.solver.factorization_info.lu_nnz)
