"""Small 3D full-wave FEM verification fixture, exp(+jwt), SI units."""
import numpy as np
from skfem import MeshTet, Basis, FacetBasis, ElementTetN1, BilinearForm, LinearForm, asm
from skfem.helpers import curl, dot
from scipy.sparse.linalg import splu
from .report import render


@BilinearForm
def stiffness(u,v,w):
    return dot(curl(u),curl(v))


@BilinearForm
def mass(u,v,w):
    return dot(u,v)


@BilinearForm
def port(u,v,w):
    return dot(u,v)-dot(u,w.n)*dot(v,w.n)


@LinearForm
def drive(v,w):
    return v[1]


def solve(spec,out=None):
    """PEC y plates, PMC x walls, TEM ports on z ends. Uniform lossless material."""
    a,b,length = [float(spec[k])*1e-3 for k in ("width_mm","height_mm","length_mm")]
    er = float(spec["er"])
    f = np.asarray(spec["frequency_hz"],float)
    nx,ny,nz = map(int,spec["cells"])
    c = 299792458.
    if (not all(np.isfinite(x) and x>0 for x in (a,b,length,er)) or min(nx,ny,nz)<1
            or nx*ny*nz>2500 or f.ndim!=1 or len(f)<2 or not np.isfinite(f).all()
            or f[0]<=0 or np.any(np.diff(f)<=0) or f[-1]>=c/(2*max(a,b)*np.sqrt(er))):
        raise ValueError("Need positive dimensions, <=2500 cells and increasing frequencies below cutoff.")
    mesh=MeshTet.init_tensor(*[np.linspace(0,d,n+1) for d,n in zip((a,b,length),(nx,ny,nz))])
    from .edge2 import select
    mesh,element=select(mesh,spec)
    basis=Basis(mesh,element)
    pec=mesh.facets_satisfying(lambda x:np.isclose(x[1],0)|np.isclose(x[1],b),boundaries_only=True)
    free=basis.complement_dofs(basis.get_dofs(facets=pec))
    faces=[FacetBasis(mesh,element,facets=mesh.facets_satisfying(
        lambda x:np.isclose(x[2],z),boundaries_only=True)) for z in (0,length)]
    K=asm(stiffness,basis)
    M=asm(mass,basis)
    B=sum(asm(port,face) for face in faces)
    D=np.column_stack([asm(drive,face) for face in faces])[free]
    beta=2*np.pi*f*np.sqrt(er)/c
    z0=4e-7*np.pi*c*b/(a*np.sqrt(er))
    load=spec.get("shunt")
    s=[]
    absorbed=[]
    if load is not None:
        from .dc import _positive
        if not set(load)<= {"z_mm","r_ohm","l_h","c_f"} or len(load)<2:
            raise ValueError("Specify shunt position and parallel R, L or C")
        z=_positive(load["z_mm"],"z_mm")*.001
        if z>=length or abs(z*nz/length-round(z*nz/length))>1e-8:
            raise ValueError("Align shunt with an interior z mesh plane")
        facets=mesh.facets_satisfying(lambda x:np.isclose(x[2],z,atol=length*1e-10,rtol=0))
        if len(facets)!=2*nx*ny:
            raise ValueError("Incomplete shunt face")
        plane=asm(port,FacetBasis(mesh,element,facets=facets))[free][:,free]
        jw=2j*np.pi*f
        y=np.zeros(len(f),complex)
        for key in ("r_ohm","l_h","c_f"):
            if key in load:
                value=_positive(load[key],key)
                y+=z0*{"r_ohm":1/value,"l_h":1/(jw*value),"c_f":jw*value}[key]
    for i,k in enumerate(beta):
        A=(K-k*k*M+1j*k*B)[free][:,free].tocsc()
        if load is not None:
            A=(A+1j*k*y[i]*plane).tocsc()
        fields=splu(A,permc_spec="MMD_AT_PLUS_A").solve(2j*k*D)
        s.append(D.T@fields/(a*b)-np.eye(2))
        if load is not None:
            absorbed.append(y[i].real*np.sum(fields.conj()*(plane@fields),axis=0).real/(a*b))
    s=np.asarray(s)
    exact=np.exp(-1j*beta*length)
    if load is not None:
        exact=exact*2/(2+y)
    phase=np.angle(s[:,1,0]/exact,deg=True)
    refl=np.maximum(abs(s[:,0,0]),abs(s[:,1,1]))
    result=dict(element_order=spec.get('element_order',1),tetrahedra=mesh.nelements,free_edges=len(free),
                reference_ohm=4e-7*np.pi*c*b/(a*np.sqrt(er)),
                max_abs_reflection=float(refl.max()),
                max_phase_error_deg=float(np.max(abs(phase))),
                max_complex_error=float(np.max(abs(s[:,1,0]-exact))),
                reciprocity_error=float(np.max(abs(s[:,1,0]-s[:,0,1]))),
                energy_error=float(np.max(abs(np.sum(abs(s)**2,axis=1)-1))),
                model="Uniform TEM line with PEC plates, magnetic side walls and matched ends.",
                frequency_hz=f.tolist(),s_real=s.real.tolist(),s_imag=s.imag.tolist())
    extra=[]
    if load is not None:
        gamma=-y/(2+y)
        loss=np.array(absorbed)
        result.update(headline=f"{max(loss[:,0]):.2%} peak shunt absorption",
                      model="Full cross-section parallel RLC sheet with TEM excitation.",
                      shunt=load,absorbed_fraction=loss.tolist(),
                      reflection_error=float(max(np.max(abs(s[:,i,i]-gamma*np.exp(-2j*beta*d)))
                                                 for i,d in enumerate((z,length-z)))),
                      energy_error=float(np.max(abs(np.sum(abs(s)**2,axis=1)+loss-1))))
        extra.append(dict(name="Absorbed power fraction",x=f/1e9,xunit="GHz",yunit="fraction",
                          lines={"FEM":loss[:,0],"TEM":4*y.real/abs(2+y)**2}))
    if out is not None:
        import skrf as rf
        rf.Network(f=f,f_unit="hz",s=s,z0=result["reference_ohm"]).write_touchstone(str(out/"guide.s2p"))
        render(out/"report.html","3D FEM · TEM verification",result,[
            dict(name="Reflection",x=f/1e9,xunit="GHz",yunit="magnitude",lines={"|S11|":abs(s[:,0,0]),"|S22|":abs(s[:,1,1])}),
            dict(name="Transmission phase error",x=f/1e9,xunit="GHz",yunit="degrees",lines={"FEM vs exact":phase})]+extra)
    return result
