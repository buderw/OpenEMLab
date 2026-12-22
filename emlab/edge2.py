"""Hierarchical 20-function first-family Nedelec tetrahedron on sorted vertices."""
import numpy as np
from skfem import ElementTetN1, MeshTet

_POINTS=np.vstack((np.zeros(3),np.eye(3)))
_GRAD=np.vstack((-np.ones(3),np.eye(3)))


class Edge2(ElementTetN1):
    maxdeg=2
    edge_dofs=2
    facet_dofs=2
    dofnames=["u^t","u^t","u^t","u^t"]
    doflocs=np.repeat(np.vstack((ElementTetN1.doflocs,
                      _POINTS[ElementTetN1.refdom.facets].mean(axis=1))),2,axis=0)

    def orient(self,mapping,i,tind=None):
        # Sorting fixes both edge direction and the two independent face traces.
        if np.any(np.diff(mapping.mesh.t,axis=0)<=0):
            raise ValueError("Edge2 requires sorted tetrahedra")
        return np.ones(mapping.mesh.nelements,dtype=int)[slice(None) if tind is None else tind]

    def lbasis(self,X,i):
        lam=np.array([1-X.sum(axis=0),*X])
        gradients=_GRAD.reshape((4,3)+(1,)*(X.ndim-1))
        if i<12:
            a,b=self.refdom.edges[i//2]
            if i%2:
                return lam[a]*gradients[b]+lam[b]*gradients[a],np.zeros_like(X)
            return super().lbasis(X,i//2)
        if i>=20:
            self._index_error()
        c,a,b=self.refdom.facets[(i-12)//2]
        if i%2:
            c,a,b=a,b,c
        edge=lam[a]*gradients[b]-lam[b]*gradients[a]
        rot=2*np.cross(gradients[a],gradients[b],axis=0)
        return lam[c]*edge,lam[c]*rot+np.cross(gradients[c],edge,axis=0)


def select(mesh,spec):
    order=spec.get("element_order",1)
    if type(order)!=int or order not in (1,2):
        raise ValueError("element_order must be 1 or 2")
    if order==1:
        return mesh,ElementTetN1()
    return MeshTet(mesh.p,np.sort(mesh.t,axis=0),sort_t=False),Edge2()
