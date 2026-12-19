"""Quasi-TEM port projection and first-order outgoing tangential boundary."""
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
from skfem import FacetBasis, asm
from .wave import port


def _surface(mesh,basis,ids):
    return asm(port,FacetBasis(mesh,basis.elem,facets=ids)).tocsc()


def radiation(mesh,basis,free,tags,pec):
    """Group external transverse faces by the adjacent volume material."""
    ids=mesh.boundary_facets()
    # Port planes are perpendicular to x. Never add loss there or to PEC.
    ids=ids[(np.ptp(mesh.p[0,mesh.facets[:,ids]],axis=0)>1e-14)&~pec[ids]]
    region=tags[mesh.f2t[0,ids]]
    return [(int(k),_surface(mesh,basis,ids[region==k])[free][:,free]) for k in np.unique(region)]


def project(mesh,basis,free,ids,tags,media,electrodes,levels=0,wave=None,local=False):
    """Solve div(eps grad V)=0 on port triangles for each unit terminal.

    D maps nodal potentials to Nedelec coefficients for -grad V on the
    oriented mesh edges. The dual current profiles G satisfy E.T G = I,
    preserving terminal voltage and current power normalization.
    """
    vertices=np.unique(mesh.facets[:,ids])
    ed=np.unique(mesh.f2e[:,ids])
    ends=mesh.edges[:,ed]
    cols=np.searchsorted(vertices,ends.T.ravel())
    D=coo_matrix((np.tile([1.,-1.],len(ed)),(np.repeat(np.arange(len(ed)),2),cols)),
                 shape=(len(ed),len(vertices))).tocsc()
    region=tags[mesh.f2t[0,ids]]
    masses={k:_surface(mesh,basis,ids[region==k])[ed][:,ed] for k in np.unique(region)}
    B=sum(media[k]["er"]*m for k,m in masses.items())
    K=(D.T@B@D).tocsc()
    potential=np.zeros((len(vertices),len(electrodes)))
    # All non-signal conductors at the port face are held at reference.
    fixed=~np.isin(basis.edge_dofs[0,ed],free)
    boundary=np.unique(cols.reshape(-1,2)[fixed])
    interior=np.setdiff1d(np.arange(len(vertices)),boundary)
    for j,nodes in enumerate(electrodes):
        indices=np.searchsorted(vertices,np.intersect1d(vertices,nodes))
        if not len(indices) or not np.isin(indices,boundary).all():
            raise ValueError("Port signal must be a PEC electrode on the end face.")
        potential[indices,j]=1.
    if len(interior):
        potential[interior]=splu(K[interior][:,interior]).solve(-(K@potential)[interior])
    fields=D@potential
    weighted=B@fields
    gram=fields.T@weighted
    if np.linalg.cond(gram)>1e10:
        raise ValueError("Degenerate transverse port geometry.")
    current=np.zeros((basis.N,len(electrodes)))
    current[basis.edge_dofs[0,ed]]=np.linalg.solve(gram,weighted.T).T
    profile=current[free]
    diagnostics=None
    if levels:
        from .port_refine import calibrate
        er=np.array([media[k]["er"] for k in region])
        T,diagnostics=calibrate(mesh,vertices,ids,ends[:,fixed].T,er,potential,gram,levels,local)
        profile=profile@T
    if wave is not None:
        from .eigenport import prepare
        rows=np.searchsorted(free,basis.edge_dofs[0,ed[~fixed]])
        wave.append(prepare(mesh,ids,vertices,ends,fixed,interior,D,fields,region,masses,rows,T if levels else None))
    return profile,gram*8.8541878128e-12,diagnostics
