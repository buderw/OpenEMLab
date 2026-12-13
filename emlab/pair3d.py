"""Experimental four-port full-wave Maxwell solver for a rectangular microstrip coupon."""
import numpy as np
from scipy.sparse import csc_matrix
from scipy.sparse.linalg import splu
from skfem import MeshTet, Basis, FacetBasis, ElementTetN1, asm
from .wave import mass, stiffness, drive
from .pair import _number, _count, _frequencies


def solve(spec):
    if spec.get("kind","microstrip")!="microstrip" or spec.get("thickness_mm",0)!=0:
        raise ValueError("3D coupon requires zero-thickness PEC microstrip.")
    w,g,h,L = [_number(spec,k,minimum=1e-4,maximum=1000)*1e-3 for k in
               ("width_mm","gap_mm","height_mm","length_mm")]
    er = _number(spec,"er",minimum=1,maximum=100)
    tand = _number(spec,"tan_delta",0,maximum=1)
    z0 = _number(spec,"z0_ohm",50,minimum=1,maximum=1000)
    n = _count(spec,"resolution",2,1,6)
    nz = _count(spec,"longitudinal_cells",12,2,100)
    margin = _number(spec,"padding_heights",5,minimum=1,maximum=30)*h
    f = _frequencies(spec)
    if len(f)>201 or f[0]<=0:
        raise ValueError("Use 1..201 positive frequencies for 3D FEM.")
    c=299792458.
    # Mesh aligned with each metal edge and the substrate-air boundary.
    # Moving the outer walls must not stretch the mesh next to the traces.
    count=int(np.ceil(2*n*(margin/(5*h))**(1/1.6)))
    outer=5*h*(np.arange(1,count+1)/(2*n))**1.6
    if count>1 and margin-outer[-2]<0.2*(outer[-1]-outer[-2]):
        outer=outer[:-1]
    outer[-1]=margin
    pos=np.r_[np.linspace(0,g/2,n+1),g/2+np.arange(1,n+1)*w/n,g/2+w+outer]
    x=np.r_[-pos[:0:-1],pos]
    y=np.r_[np.linspace(0,h,n+1),h+outer]
    if (len(x)-1)*(len(y)-1)*nz>6000:
        raise ValueError("Mesh exceeds the local preview limit (6000 cells).")
    mesh=MeshTet.init_tensor(x,y,np.linspace(0,L,nz+1))
    element=ElementTetN1()
    basis=Basis(mesh,element)
    def in_strip(a):
        return (abs(a)>g/2)&(abs(a)<g/2+w)
    pec=mesh.facets_satisfying(lambda p:(p[1]==0)|((abs(p[1]-h)<1e-12)&in_strip(p[0])))
    free=basis.complement_dofs(basis.get_dofs(facets=pec))
    # Voltage is the average of the vertical line integrals across strip width.
    # The transpose of this same functional applies a uniform current sheet.
    columns=[]
    for end in (0,L):
        for sign in (-1,1):
            faces=mesh.facets_satisfying(lambda p:
                (abs(p[2]-end)<1e-12)&(p[1]<h)&in_strip(p[0])&(p[0]*sign>0),
                boundaries_only=True)
            if len(faces)!=2*n*n:
                raise ValueError("Inconsistent lumped port mesh.")
            columns.append(asm(drive,FacetBasis(mesh,element,facets=faces))/w)
    G=np.column_stack(columns)[free]
    boundary=csc_matrix(G)@csc_matrix(G.T)
    slab=mesh.elements_satisfying(lambda p:p[1]<h)
    K=asm(stiffness,basis)[free][:,free]
    M=(asm(mass,basis)+(er*(1-1j*tand)-1)*asm(mass,basis.with_elements(slab)))[free][:,free]
    scattering=[]
    residual=[]
    for freq in f:
        omega=2*np.pi*freq
        factor=1j*omega*4e-7*np.pi/z0
        A=(K-(omega/c)**2*M+factor*boundary).tocsc()
        rhs=2*factor*G
        fields=splu(A,permc_spec="MMD_AT_PLUS_A").solve(rhs)
        residual.append(float(np.linalg.norm(A@fields-rhs)/np.linalg.norm(rhs)))
        scattering.append(G.T@fields-np.eye(4))
    s=np.array(scattering)
    warnings=["Experimental 3D coupon. PEC traces, uniform substrate, magnetic side and top walls, width-averaged lumped feeds.",
              "Includes end launch effects. Repeat with finer transverse and longitudinal mesh and larger air region."]
    if f.max()*np.sqrt(er)*L/nz/c>1/15:
        warnings.append("Longitudinal mesh is coarser than 15 cells per dielectric wavelength.")
    return dict(frequency_hz=f.tolist(),s_real=s.real.tolist(),s_imag=s.imag.tolist(),z0_ohm=z0,
                mesh=dict(tetrahedra=mesh.nelements,free_edges=len(free)),
                max_relative_residual=max(residual),warnings=warnings)
