"""Electrostatic loading at one radial feed of a microstrip ring."""
import numpy as np
from scipy.constants import epsilon_0
from scipy.sparse.linalg import spsolve
from skfem import MeshTet, Basis, ElementTetP1, asm
from skfem.models.poisson import laplace


def capacitance(radius_mm,width_mm,height_mm,foil_mm,er,gap_mm,feed_width_mm,level=1):
    """Increment in ring capacitance with one grounded feed. Half-domain by symmetry."""
    h,t,w=height_mm,foil_mm,width_mm
    half=feed_width_mm/2
    if not 0<gap_mm<h or not 0<half<4*h<radius_mm-width_mm/2 or level not in (1,2,3):
        raise ValueError("Check ring feed, local domain size and refinement.")
    def grid(nodes):
        return np.concatenate([np.linspace(a,b,level,endpoint=False) for a,b in zip(nodes,nodes[1:])]
                              +[np.array(nodes[-1:])])
    x=grid([-w-3*h,-w-h,-w,-.7*w,-.4*w,-.3,-.08,0,gap_mm/3,2*gap_mm/3,
            gap_mm,gap_mm+.08,gap_mm+.3,gap_mm+1,gap_mm+2,gap_mm+4*h])
    y=grid([0,half*.3,half*.6,half*.85,half,half+.12,half+.4,half+1,half+2,4*h])
    z=grid([0,h*.4,h*.75,h-.1,h,h+t,h+t+.08,h+t+.3,h+t+1,h+t+2,h+t+4*h])
    if any(np.min(np.diff(axis))<=0 for axis in [x,y,z]):
        raise ValueError("Unordered local gap mesh.")
    grid_mesh=MeshTet.init_tensor(x,y,z)
    X,Y,Z=grid_mesh.p
    # Warp the two strip edges to the circular contours. Retain the feed plane.
    outer=radius_mm+w/2
    R=outer+np.clip(X,-w,0)
    shift=(np.sqrt(R*R-Y*Y)-R)*np.clip(1-X/gap_mm,0,1)
    mesh=MeshTet(np.array([X+shift,Y,Z])*1e-3,grid_mesh.t,sort_t=False)
    basis=Basis(mesh,ElementTetP1())
    core=np.flatnonzero(Z[mesh.t].mean(axis=0)<h)
    K=asm(laplace,basis)+(er-1)*asm(laplace,basis.with_elements(core))
    copper=(Z>=h)&(Z<=h+t)
    trace=copper&(X>=-w)&(X<=0)
    feed=copper&(X>=gap_mm)&(Y<=half)
    def energy(ground):
        potential=trace.astype(float)
        free=np.flatnonzero(~(trace|ground))
        potential[free]=spsolve(K[free][:,free].tocsc(),-(K@potential)[free])
        return 2*epsilon_0*float(potential@(K@potential))
    return energy((Z==0)|feed)-energy(Z==0)


def loaded(free_hz,impedance,capacitance_f):
    """Opposed identical shunt loads at voltage maxima of the excited branch."""
    from scipy.optimize import brentq
    if capacitance_f<0 or np.any(np.asarray(impedance)<=0):
        raise ValueError("Use passive ring loading.")
    def resonance(n,f,z):
        return brentq(lambda x: n*np.pi*(x/f-1)+2*np.arctan(np.pi*x*z*capacitance_f),0,f)
    return np.array([resonance(n,f,z) for n,(f,z) in enumerate(zip(free_hz,impedance,strict=True),1)])
