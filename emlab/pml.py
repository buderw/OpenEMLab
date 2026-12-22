"""Quadratic coordinate stretch along z for the exp(+jwt) formulation."""
import numpy as np
from skfem import BilinearForm, asm
from skfem.helpers import curl


def correction(basis,lo,hi,depth,strength):
    """Add to isotropic stiffness and mass in the two exterior air slabs."""
    def stretch(w):
        t=np.maximum(0,np.maximum(lo-w.x[2],w.x[2]-hi))/depth
        return 1-1j*strength*t*t

    def tensor(a,b,s):
        return (s-1)*(a[0]*b[0]+a[1]*b[1])+(1/s-1)*a[2]*b[2]

    @BilinearForm(dtype=complex)
    def stiffness(u,v,w):
        return tensor(curl(u),curl(v),1/stretch(w))

    @BilinearForm(dtype=complex)
    def mass(u,v,w):
        return tensor(u,v,stretch(w))

    return asm(stiffness,basis),asm(mass,basis)


def settings(config):
    if not isinstance(config,dict) or set(config)!={"depth_mm","strength","cells"}:
        raise ValueError("z_pml requires depth_mm, strength and cells")
    depth,strength,count=(config[k] for k in ("depth_mm","strength","cells"))
    if (type(count)!=int or not 2<=count<=32 or
            any(type(x) not in (float,int) or not np.isfinite(x) or x<=0 for x in (depth,strength))):
        raise ValueError("Use 2..32 PML cells and positive finite depth and strength.")
    return depth,strength,count


def control(order=2,strength=4.,cells=16):
    """TEM incident at z=0 with a PEC-backed absorber after 10 mm of air."""
    from skfem import MeshTet, Basis, FacetBasis
    from scipy.sparse.linalg import splu
    from . import wave,edge2
    a,b,length,depth=.004,.002,.01,.03
    z=np.r_[np.linspace(0,length,9),length+np.linspace(0,depth,cells+1)[1:]]
    mesh,element=edge2.select(MeshTet.init_tensor(np.array([0,a]),np.array([0,b]),z),dict(element_order=order))
    fixed=mesh.facets_satisfying(lambda x:np.isclose(x[1],0)|np.isclose(x[1],b)|
                                 np.isclose(x[2],z[-1]),boundaries_only=True)
    feed=mesh.facets_satisfying(lambda x:np.isclose(x[2],0),boundaries_only=True)
    face=FacetBasis(mesh,element,facets=feed)
    basis=Basis(mesh,element)
    free=basis.complement_dofs(basis.get_dofs(facets=fixed))
    dk,dm=correction(basis,0,length,depth,strength)
    K=asm(wave.stiffness,basis)+dk
    M=asm(wave.mass,basis)+dm
    B=asm(wave.port,face)
    drive=asm(wave.drive,face)[free]
    out=[]
    for f in (3e9,5e9,8e9):
        k=2*np.pi*f/299792458.
        A=(K-k*k*M+1j*k*B)[free][:,free].tocsc()
        E=splu(A).solve(2j*k*drive)
        gamma=drive@E/(a*b)-1
        exact=-np.exp(-2j*k*(length+depth-1j*strength*depth/3))
        out.append(dict(frequency_hz=f,reflection=float(abs(gamma)),error=float(abs(gamma-exact))))
    return out
