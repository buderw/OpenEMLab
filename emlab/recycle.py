"""Bounded Galerkin trial space built from successful full Maxwell solves."""
import numpy as np


class Snapshots:
    def __init__(self, nports):
        self.nports = nports
        self.Q = None
        self.accepted = []
        self.direct = []
        self.projected = None
        self.projections = 0

    def add(self, i, fields):
        self.direct.append(i)
        self.projected = None
        if self.Q is None or self.Q.shape[1]+self.nports > 96:
            self.Q = np.linalg.qr(fields,mode="reduced")[0]
            return
        # Twice project to keep nearly dependent snapshots orthogonal.
        D = fields.copy()
        for _ in range(2):
            D -= self.Q @ (self.Q.conj().T @ D)
        U, values, _ = np.linalg.svd(D,full_matrices=False)
        self.Q = np.column_stack((self.Q,U[:,values>np.linalg.norm(fields)*1e-10]))

    def trial(self, base, profiles, drive, rhs, affine=None):
        Q = self.Q
        if Q is None or len(self.direct)<2:
            return None
        # Eliminate terminal currents only in the small projected system.
        P = Q.conj().T @ profiles
        R = profiles.T @ Q
        if affine is None:
            reduced=Q.conj().T @ (base @ Q)
        else:
            if self.projected is None:
                self.projected=[Q.conj().T @ (matrix @ Q) for _,matrix in affine]
                self.projections+=1
            reduced=sum(scale*m for (scale,_),m in zip(affine,self.projected,strict=True))
        small = reduced + drive*(P @ R)
        try:
            fields = Q @ np.linalg.solve(small,2*drive*P)
        except np.linalg.LinAlgError:
            return None
        return np.vstack((fields,drive*(profiles.T@fields-rhs[-self.nports:])))
