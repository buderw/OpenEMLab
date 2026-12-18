"""Rotationally periodic edge-element model of an isolated microstrip ring."""
import numpy as np
from scipy.constants import c
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
from skfem import Basis, ElementTetN1, MeshTet, asm

from .wave import stiffness, mass


def _axis(length, first):
    offsets=[0.]
    while offsets[-1]+first*1.4 < length:
        offsets.append(offsets[-1]+first)
        first*=1.4
    return np.array([*offsets,length])


def solve(radius_mm,width_mm,height_mm,foil_mm,er,*,cells=8,sectors=192,
          harmonics=(1,2,3),padding=5.,mask_mm=0.,mask_er=1.):
    """Lossless PEC approximation, one tetrahedral sector per angular step."""
    r,w,h,t=radius_mm,width_mm,height_mm,foil_mm
    if (not np.isfinite([r,w,h,t,er,padding,mask_mm,mask_er]).all()
            or min(w,h,t,padding)<=0 or min(er,mask_er)<1 or mask_mm<0
            or r<=w/2+padding*h or type(cells)!=int or not 3<=cells<=32
            or type(sectors)!=int or not 24<=sectors<=2048 or not harmonics
            or any(type(i)!=int or not 1<=i<sectors/2 for i in harmonics)):
        raise ValueError("Check ring geometry, domain size and angular resolution.")
    angle=2*np.pi/sectors
    left,right=r-w/2,r+w/2
    d=_axis(padding*h,h/cells/2)
    radii=np.r_[left-d[:0:-1],np.linspace(left,right,2*cells+1),right+d[1:]]
    z=np.r_[np.linspace(0,h,cells+1),h+t,h+t+mask_mm+d[1:]]
    if mask_mm:
        z=np.sort(np.r_[z,h+t+mask_mm])
    grid=MeshTet.init_tensor(radii,[0.,angle],z)
    radius,theta,depth=grid.p
    xyz=np.array([radius*np.cos(theta),radius*np.sin(theta),depth])*1e-3
    mesh=MeshTet(xyz,grid.t,sort_t=False)
    basis=Basis(mesh,ElementTetN1())
    a,b=mesh.edges
    mid=grid.p[:,mesh.t].mean(axis=1)
    metal=(mid[0]>left)&(mid[0]<right)&(mid[2]>h)&(mid[2]<h+t)
    fixed=(depth[a]==0)&(depth[b]==0)
    fixed[mesh.t2e[:,metal].ravel()]=True
    free=np.flatnonzero(~fixed)
    # Identify tangential edge integrals across the two rotated faces.
    node={(radius[i],depth[i]):i for i in np.flatnonzero(theta==0)}
    edge={(i,j):k for k,(i,j) in enumerate(mesh.edges.T)}
    dest=np.arange(len(a))
    sign=np.ones(len(a))
    seam=(theta[a]>0)&(theta[b]>0)
    for k in np.flatnonzero(seam):
        i,j=(node[radius[v],depth[v]] for v in (a[k],b[k]))
        dest[k]=edge[min(i,j),max(i,j)]
        sign[k]=1 if i<j else -1
    if fixed[dest[free]].any():
        raise ValueError("Inconsistent PEC at periodic seam.")
    unique,cols=np.unique(dest[free],return_inverse=True)
    K=asm(stiffness,basis)[free][:,free]
    M=asm(mass,basis)
    for factor,region in [(er,mid[2]<h),(mask_er,(mid[2]>h)&(mid[2]<h+t+mask_mm)&~metal)]:
        if factor!=1 and region.any():
            M=M+(factor-1)*asm(mass,basis.with_elements(np.flatnonzero(region)))
    M=M[free][:,free]
    modes=[]
    for n in harmonics:
        weights=sign[free]*np.exp(1j*n*angle*seam[free])
        P=coo_matrix((weights,(np.arange(len(free)),cols)),shape=(len(free),len(unique))).tocsc()
        A=P.conj().T@K@P
        B=P.conj().T@M@P
        # Search near the expected fundamental radial branch for this harmonic.
        target=(n/(r*1e-3))**2/((er+1)/2)
        vals,vectors=eigsh(A,k=3,M=B,sigma=target,which="LM",tol=1e-10,
                           v0=np.random.default_rng(0).normal(size=len(unique)))
        valid=np.flatnonzero(vals>target*.1)
        if not len(valid):
            raise ValueError("No resolved ring mode. Check mesh and domain.")
        j=valid[np.argmin(vals[valid])]
        val,v=vals[j],vectors[:,j]
        residual=np.linalg.norm(A@v-val*(B@v))/np.linalg.norm(val*(B@v))
        if not np.isfinite(residual) or residual>1e-5:
            raise ValueError("Unresolved ring eigenpair.")
        modes.append(dict(harmonic=n,frequency_hz=float(c*np.sqrt(val)/(2*np.pi)),residual=float(residual)))
    return dict(cells=cells,sectors=sectors,tetrahedra=mesh.nelements,free_edges=len(unique),modes=modes)
