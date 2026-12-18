"""Experimental four-port Maxwell solver for a layered uniform pair coupon."""
import numpy as np
from scipy.sparse import csc_matrix
from scipy.sparse.linalg import splu
from skfem import MeshTet, Basis, FacetBasis, ElementTetN1, asm
from .wave import mass, stiffness, drive, port
from .materials import stack, surface_impedance
from .pair import _number, _count, _frequencies


def solve(spec):
    if spec.get("kind","microstrip") not in ("microstrip","stripline"):
        raise ValueError("Select microstrip or stripline.")
    if spec.get("kind","microstrip")=="microstrip" and "top_height_mm" in spec:
        raise ValueError("Use above_layers for a coating on microstrip.")
    w,g,L = [_number(spec,k,minimum=1e-4,maximum=1000)*1e-3 for k in
             ("width_mm","gap_mm","length_mm")]
    t = _number(spec,"thickness_mm",0,maximum=10)*1e-3
    rho = _number(spec,"rho_ohm_m",1.724e-8 if t else 0,maximum=1)
    if rho and not t:
        raise ValueError("Surface losses require finite trace thickness.")
    z0 = _number(spec,"z0_ohm",50,minimum=1,maximum=1000)
    n = _count(spec,"resolution",2,1,6)
    nz = _count(spec,"longitudinal_cells",12,2,100)
    padding = _number(spec,"padding_heights",5,minimum=1,maximum=30)
    f = _frequencies(spec)
    if not 2<=len(f)<=201 or f[0]<=0:
        raise ValueError("Use 2..201 positive frequencies for 3D FEM.")
    media=stack(spec,t,f,padding)
    h=media.h
    margin=padding*h
    if min(layer["thickness_mm"] for layer in media.layers)<1e-5:
        raise ValueError("3D mesh requires at least 10 nm per layer.")
    zs=[surface_impedance(spec.get(name,{"model":"smooth"}),f,rho)
        for name in ("trace_roughness","plane_roughness")]
    if rho:
        depth=np.sqrt(rho/(np.pi*f[0]*4e-7*np.pi))
        if min(t,w)<3*depth:
            raise ValueError("Thick-conductor surface model requires width and thickness >= 3 skin depths at the lowest frequency.")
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
    y=[0.]
    bounds=[]
    for layer in media.layers:
        start=y[-1]
        d=layer["thickness_mm"]*1e-3
        count=1 if layer["id"]=="gap" else max(1,round(n*d/h))
        if layer["id"]=="air":
            y.extend(start+outer)
        else:
            if count>100:
                raise ValueError("Excessive dielectric thickness ratio.")
            y.extend(np.linspace(start,start+d,count+1)[1:])
        bounds.append((start,y[-1]))
    y=np.array(y)
    if (len(x)-1)*(len(y)-1)*nz>6000:
        raise ValueError("Mesh exceeds the local preview limit (6000 cells).")
    mesh=MeshTet.init_tensor(x,y,np.linspace(0,L,nz+1))
    def in_strip(a):
        return (abs(a)>g/2)&(abs(a)<g/2+w)
    if t:
        mesh=mesh.remove_elements(lambda p:in_strip(p[0])&(p[1]>h)&(p[1]<h+t))
    element=ElementTetN1()
    basis=Basis(mesh,element)
    planes=mesh.facets_satisfying(lambda p:(p[1]==0)|((p[1]==y[-1])&bool(media.top)),boundaries_only=True)
    def metal(p):
        horizontal=in_strip(p[0])&((abs(p[1]-h)<1e-12)|(abs(p[1]-h-t)<1e-12))
        wall=(p[1]>h)&(p[1]<h+t)&((abs(abs(p[0])-g/2)<1e-12)|(abs(abs(p[0])-g/2-w)<1e-12))
        return horizontal|wall
    traces=mesh.facets_satisfying(metal,boundaries_only=bool(t))
    if not len(traces) or not len(planes):
        raise ValueError("Missing conductor boundary.")
    free=np.arange(basis.N) if rho else basis.complement_dofs(basis.get_dofs(facets=np.r_[planes,traces]))
    metal_terms=[]
    overrides=spec.get("face_roughness",{})
    if not isinstance(overrides,dict) or (overrides and not rho):
        raise ValueError("Face roughness requires a map and finite conductivity.")
    if rho:
        levels=mesh.p[1,mesh.facets[:,traces]].mean(axis=0)
        groups={"trace_bottom":traces[abs(levels-h)<1e-12],
                "trace_top":traces[abs(levels-h-t)<1e-12],
                "trace_sides":traces[(levels>h+1e-12)&(levels<h+t-1e-12)]}
        levels=mesh.p[1,mesh.facets[:,planes]].mean(axis=0)
        groups["plane_lower"]=planes[levels==0]
        if media.top:
            groups["plane_upper"]=planes[levels>0]
        if set(overrides)-set(groups):
            raise ValueError("Unknown or absent conductor face.")
        if sum(map(len,groups.values()))!=len(traces)+len(planes):
            raise ValueError("Unassigned surface impedance facet.")
        for name,faces in groups.items():
            impedance=surface_impedance(overrides[name],f,rho) if name in overrides else zs[int(name.startswith("plane"))]
            metal_terms.append((name,asm(port,FacetBasis(mesh,element,facets=faces)),impedance))
    # Voltage is the average of the vertical line integrals across strip width.
    # The transpose of this same functional applies a uniform current sheet.
    columns=[]
    for end in (0,L):
        for sign in (-1,1):
            faces=mesh.facets_satisfying(lambda p:
                (abs(p[2]-end)<1e-12)&(p[1]<h)&in_strip(p[0])&(p[0]*sign>0),
                boundaries_only=True)
            if len(faces)!=2*n*np.count_nonzero(y<h-1e-12):
                raise ValueError("Inconsistent lumped port mesh.")
            columns.append(asm(drive,FacetBasis(mesh,element,facets=faces))/w)
    G=np.column_stack(columns)[free]
    boundary=csc_matrix(G)@csc_matrix(G.T)
    K=asm(stiffness,basis)[free][:,free]
    terms=[]
    counts={}
    for (a,b),layer,spectrum in zip(bounds,media.layers,media.relative_eps):
        ids=mesh.elements_satisfying(lambda p:(p[1]>a)&(p[1]<b))
        counts[layer["id"]]=int(len(ids))
        terms.append((asm(mass,basis.with_elements(ids))[free][:,free],layer["er"]*spectrum))
    if sum(counts.values())!=mesh.nelements or min(counts.values())==0:
        raise ValueError("Check dielectric region allocation.")
    losses=[]
    balance=[]
    scattering=[]
    residual=[]
    for idx,freq in enumerate(f):
        omega=2*np.pi*freq
        factor=1j*omega*4e-7*np.pi/z0
        M=sum(mat*er[idx] for mat,er in terms)
        A=K-(omega/c)**2*M+factor*boundary
        for _,surface,z in metal_terms:
            A=A+surface*(factor*z0/z[idx])
        A=A.tocsc()
        rhs=2*factor*G
        fields=splu(A,permc_spec="MMD_AT_PLUS_A").solve(rhs)
        residual.append(float(np.linalg.norm(A@fields-rhs)/np.linalg.norm(rhs)))
        scattering.append(G.T@fields-np.eye(4))
        # Unit incident single-ended voltage vector in differential combination.
        u=(fields[:,0]-fields[:,1])/np.sqrt(2)
        parts={}
        for layer,(mat,eps) in zip(media.layers,terms):
            parts[layer["id"]]=float(-omega*eps[idx].imag*z0/(4e-7*np.pi*c*c)*np.vdot(u,mat@u).real)
        for name,surface,z in metal_terms:
            parts[name]=float(z0*(1/z[idx]).real*np.vdot(u,surface@u).real)
        outgoing=(scattering[-1][:,0]-scattering[-1][:,1])/np.sqrt(2)
        balance.append(float(abs(1-np.vdot(outgoing,outgoing).real-sum(parts.values()))))
        losses.append(parts)
    s=np.array(scattering)
    warnings=["Experimental 3D coupon with magnetic side walls and width-averaged lumped feeds to the lower plane.",
              "Includes end launch effects. Repeat with finer transverse and longitudinal mesh and larger air region."]
    if rho:
        warnings.append("Thick-conductor impedance boundaries model skin loss. No microscopic texture or interior current mesh.")
        if any(v["model"]=="hammerstad" for v in overrides.values()) or any(spec.get(k,{}).get("model")=="hammerstad" for k in ("trace_roughness","plane_roughness")):
            warnings.append("Hammerstad adjusts resistance only. Roughness-induced delay is omitted.")
        if any(v.get("model") == "modified_hammerstad" for v in
               [spec.get("trace_roughness", {}), spec.get("plane_roughness", {}), *overrides.values()]):
            warnings.append("Modified Hammerstad scales resistance and reactance equally. Use causal_hammerstad for broadband timing.")
    if f.max()*np.sqrt(media.er.max())*L/nz/c>1/15:
        warnings.append("Longitudinal mesh is coarser than 15 cells per dielectric wavelength.")
    return dict(frequency_hz=f.tolist(),s_real=s.real.tolist(),s_imag=s.imag.tolist(),z0_ohm=z0,
                mesh=dict(tetrahedra=mesh.nelements,free_edges=len(free),dielectric_tetrahedra=counts,
                          trace_facets=len(traces),plane_facets=len(planes)),
                power_fractions=losses,max_energy_error=max(balance),
                materials=dict(layers_bottom_to_top=media.layers,face_roughness=overrides,
                    trace_roughness=spec.get("trace_roughness",{"model":"smooth"}),
                    plane_roughness=spec.get("plane_roughness",{"model":"smooth"})),
                conductor_model="surface impedance" if rho else "PEC",
                trace_rs_ohm=zs[0].real.tolist(),plane_rs_ohm=zs[1].real.tolist(),
                max_relative_residual=max(residual),warnings=warnings)
