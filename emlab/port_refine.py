"""Terminal impedance sensitivity to transverse P1 mesh refinement."""
import numpy as np
from scipy.constants import epsilon_0, mu_0
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu


def _split(xy, tri, fixed, potentials):
    edges = np.vstack((tri[:, [0,1]], tri[:, [1,2]], tri[:, [2,0]], fixed))
    pairs, inverse = np.unique(np.sort(edges, axis=1), axis=0, return_inverse=True)
    mids = len(xy) + inverse.ravel()
    ab, bc, ca = mids[:3*len(tri)].reshape(3, -1)
    wall = mids[3*len(tri):]
    a, b, c = tri.T
    return (np.vstack((xy, xy[pairs].mean(axis=1))),
            np.vstack((np.c_[a,ab,ca], np.c_[b,bc,ab], np.c_[c,ca,bc], np.c_[ab,bc,ca])),
            np.vstack((np.c_[fixed[:,0],wall], np.c_[wall,fixed[:,1]])),
            np.vstack((potentials, potentials[pairs].mean(axis=1))))


def _local(xy, tri, fixed, potentials, er):
    """Refine within two local diameters of PEC tips, splitting shared edges once."""
    from scipy.spatial import cKDTree
    degree = np.bincount(fixed.ravel(), minlength=len(xy))
    tips = xy[degree == 1]
    if not len(tips):
        raise ValueError("Edge refinement requires open sheet ends on the port face")
    q = xy[tri]
    diameter = np.linalg.norm(q-np.roll(q,1,axis=1),axis=2).max(axis=1)
    marked = cKDTree(tips).query(q.mean(axis=1))[0] <= 2*diameter
    edges = np.stack([tri,np.roll(tri,-1,axis=1)],axis=2)
    pairs, inv = np.unique(np.sort(np.vstack([edges.reshape(-1,2),fixed]),axis=1),
                           axis=0, return_inverse=True)
    face_ids = inv.ravel()[:tri.size].reshape(tri.shape)
    split = np.unique(face_ids[marked])
    ids = np.full(len(pairs),-1)
    ids[split] = len(xy)+np.arange(len(split))
    mids = ids[face_ids]
    walls = ids[inv.ravel()[tri.size:]]
    hit = walls>=0
    fixed = np.vstack([fixed[~hit],np.c_[fixed[hit,0],walls[hit]],np.c_[walls[hit],fixed[hit,1]]])
    # Rotate each partial split to start on the first marked edge following an unmarked one.
    count = (mids>=0).sum(axis=1)
    start = ((mids>=0)&(np.roll(mids,1,axis=1)<0)).argmax(axis=1)
    order = (start[:,None]+np.arange(3))%3
    a,b,c = np.take_along_axis(tri,order,axis=1).T
    u,v,w = np.take_along_axis(mids,order,axis=1).T
    triangles, media = [], []
    for n, children in enumerate([[(a,b,c)], [(a,u,c),(u,b,c)],
                                  [(a,u,c),(u,b,v),(u,v,c)],
                                  [(a,u,w),(u,b,v),(w,v,c),(u,v,w)]]):
        for child in children:
            triangles.append(np.column_stack(child)[count==n])
            media.append(er[count==n])
    return (np.vstack([xy,xy[pairs[split]].mean(axis=1)]),np.vstack(triangles),fixed,
            np.vstack([potentials,potentials[pairs[split]].mean(axis=1)]),np.concatenate(media))


def _energy(xy, tri, fixed, potentials, er):
    q = xy[tri]
    u, v = q[:,1]-q[:,0], q[:,2]-q[:,0]
    area2 = abs(u[:,0]*v[:,1] - u[:,1]*v[:,0])
    delta = np.roll(q,1,axis=1) - np.roll(q,-1,axis=1)
    blocks = (delta @ delta.transpose(0,2,1)) * (er/(2*area2))[:,None,None]
    K = coo_matrix((blocks.ravel(), (tri.repeat(3,axis=1).ravel(), np.tile(tri,3).ravel())),
                   shape=(len(xy),len(xy))).tocsc()
    free = np.setdiff1d(np.arange(len(xy)), fixed.ravel())
    V = potentials.copy()
    V[free] = 0.
    if len(free):
        V[free] = splu(K[free][:,free]).solve(-(K @ V)[free])
    return V.T @ (K @ V)


def _congruence(A, B):
    """Symmetric positive solution of X A X = B. Preserve terminal permutations."""
    R = np.linalg.cholesky((A+A.T)/2)
    vals, vecs = np.linalg.eigh(R.T @ ((B+B.T)/2) @ R)
    if np.any(vals <= 0):
        raise ValueError("Non-positive transverse energy matrix.")
    X = np.linalg.solve(R.T, vecs)
    return (X * np.sqrt(vals)) @ X.T


def calibrate(mesh, vertices, ids, fixed_edges, er, potentials, gram, levels, local=False):
    if len(ids) * 4**(min(levels,2) if local else levels) > 60000:
        raise ValueError("Reduce port_refinements to stay within 60000 triangles per face.")
    xy = mesh.p[1:,vertices].T
    tri = np.searchsorted(vertices, mesh.facets[:,ids].T)
    fixed = np.searchsorted(vertices, fixed_edges)
    history = []
    for level in range(levels+1):
        if local and level>2:
            xy,tri,fixed,potentials,er = _local(xy,tri,fixed,potentials,er)
            if len(tri)>60000:
                raise ValueError("Reduce port_refinements to stay within 60000 triangles per face.")
        elif level:
            xy, tri, fixed, potentials = _split(xy, tri, fixed, potentials)
            er = np.tile(er,4)
        dielectric = _energy(xy, tri, fixed, potentials, er)
        if not level and not np.allclose(dielectric, gram, rtol=1e-7, atol=1e-9):
            raise ValueError("Port energy inconsistent with the volume mesh.")
        vacuum = _energy(xy, tri, fixed, potentials, 1.)
        C = dielectric * epsilon_0
        Z = _congruence(C, mu_0*np.linalg.inv(vacuum))
        if not level:
            original = Z
        row = dict(triangles=len(tri), impedance_ohm=Z.tolist(), capacitance_F_per_m=C.tolist())
        if len(Z)==2:
            row["differential_ohm"] = float(Z[0,0]+Z[1,1]-2*Z[0,1])
        history.append(row)
    T = _congruence(original, Z)
    return T, dict(levels=history, current_transform=T.tolist())
