"""Lossless vector waveguide modes on a planar tetrahedral mesh boundary."""
import numpy as np
from scipy.sparse import bmat, coo_matrix, csr_matrix
from scipy.sparse.linalg import LinearOperator, eigs, splu


def prepare(mesh, ids, vertices, ends, fixed, interior, D, fields, regions, masses, rows, transform):
    """Assemble transverse curl energy and longitudinal nodal mass by material."""
    xy = mesh.p[1:, vertices].T
    tri = np.sort(np.searchsorted(vertices, mesh.facets[:, ids].T), axis=1)
    q = xy[tri]
    u, v = q[:, 1]-q[:, 0], q[:, 2]-q[:, 0]
    area = abs(u[:, 0]*v[:, 1]-u[:, 1]*v[:, 0])/2
    a, b, c = tri.T
    # Each circulation has two forward edges and one backward edge.
    keys = np.searchsorted(vertices, ends.T) @ [len(vertices), 1]
    order = keys.argsort()
    target = np.c_[a, b, a]*len(vertices)+np.c_[b, c, c]
    edges = order[np.searchsorted(keys[order], target)]
    loop = csr_matrix((np.tile([1., 1., -1.], len(tri)), edges.ravel(),
                       np.arange(0, 3*len(tri)+1, 3)), shape=(len(tri), len(keys)))[:, ~fixed]
    curl = loop.T @ loop.multiply((1/area)[:, None])
    grad = D[~fixed][:, interior]
    terms = {}
    for tag, mass in masses.items():
        pick = regions == tag
        t = tri[pick]
        local = area[pick, None, None]*(1+np.eye(3))/12
        nodal = coo_matrix((local.ravel(), (t.repeat(3, axis=1).ravel(), np.tile(t, 3).ravel())),
                           shape=(len(xy), len(xy))).tocsc()
        terms[tag] = mass[~fixed][:, ~fixed], nodal[interior][:, interior]
    M = sum(m for m, _ in terms.values())
    return rows, transform, fields[~fixed], curl, grad, M, terms


def solve(data, k, eps):
    """Return reciprocal terminal current profiles from propagating modal fields."""
    rows, transform, static, curl, grad, M, terms = data
    Me = sum(eps[j]*m for j, (m, _) in terms.items())
    N = sum(eps[j]*n for j, (_, n) in terms.items())
    # lambda=beta^2/k^2. Auxiliary scalar w=lambda*v, with Ez=-j beta v.
    # grad is the signed incidence in the same orientation as the static fields.
    A = bmat([[Me-curl/(k*k), M@grad], [grad.T@Me, k*k*N]], format="csc")
    n, count = static.shape
    shift = max(eps[j] for j in terms)*1.05
    B = bmat([[M, None], [None, N*0]], format="csc")
    try:
        lu = splu(A-shift*B)
        op = LinearOperator((n, n), lambda x: lu.solve(np.r_[M@x, np.zeros(N.shape[0])])[:n],
                            dtype=float)
        wanted = min(count+6, n-2)
        if wanted <= count:
            raise ValueError("Refine the wave port mesh.")
        vals, E = eigs(op, k=wanted, v0=np.random.default_rng(42).normal(size=n), tol=1e-11)
    except RuntimeError as exc:
        raise ValueError("Wave port eigensolve failed. Refine the end face.") from exc
    lam = shift+1/vals
    keep = (abs(lam.imag)<1e-7) & (lam.real>1e-6)
    if keep.sum() < count or keep.all() or np.any(lam.real[keep] >= shift):
        raise ValueError("Unresolved propagating modes. Check port size, mesh and frequency.")
    lam, E = lam.real[keep], E[:, keep]
    # Retrieve the algebraic variable with the same shifted solve.
    W = lu.solve(np.vstack((M@E.real, np.zeros((N.shape[0], len(lam))))))[n:]*(lam-shift)
    Wi = lu.solve(np.vstack((M@E.imag, np.zeros((N.shape[0], len(lam))))))[n:]*(lam-shift)
    W = W+1j*Wi
    H = M@(E-grad@(W/lam))
    err = Me@E-(curl@E)/(k*k)-H*lam
    # Check both transverse and longitudinal equations independently.
    scalar = grad.T@H + (k*k)*(N@W)/lam
    scale = np.linalg.norm(Me@E, axis=0)
    residual = float(np.max(np.maximum(np.linalg.norm(err, axis=0),
                                       np.linalg.norm(scalar, axis=0))/scale))
    if not np.isfinite(residual) or residual > 1e-6:
        raise ValueError("Inaccurate wave port eigenpair. Check frequency and mesh.")
    # Least-squares projection onto the entire propagating space keeps the
    # definition independent of rotations in a degenerate TEM eigenspace.
    X = np.column_stack((E.real, E.imag))
    H *= np.sqrt(lam)
    Y = np.column_stack((H.real, H.imag))
    coeff = np.linalg.pinv(X.T@(M@X), rcond=1e-10) @ (X.T@(M@static))
    delta = static-X@coeff
    mismatch = np.sqrt(np.sum(delta*(M@delta), axis=0)/np.sum(static*(M@static), axis=0))
    current = Y@coeff
    gram = static.T@current
    if np.linalg.cond(gram)>1e8 or max(mismatch)>.5:
        raise ValueError("Waveguide modes poorly represent signal terminals. Check returns and clearance.")
    profile = np.linalg.solve(gram.T, current.T).T
    if transform is not None:
        profile = profile@transform
    return rows, profile, dict(effective_indices=sorted(np.sqrt(lam).tolist(), reverse=True),
                               max_relative_residual=residual, projection_error=mismatch.tolist())
