"""Multiport driven Maxwell solution on a layered KiCad cutout, exp(+jwt)."""
from pathlib import Path
import numpy as np
import shapely as sh
from scipy.sparse import csc_matrix, coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import splu
from skfem import MeshTet, Basis, FacetBasis, ElementTetN1, LinearForm, asm
from .board import Board, _positive
from .solid import _planar
from .routes import _dielectric
from .materials import _relative_eps, surface_impedance
from .wave import stiffness, mass
from .pair import _frequencies


@LinearForm
def vertical(v,w):
    return v[2]


def shift_reference(s,f,delays_ps):
    """Remove matched lossless line delays, one per single-ended port."""
    d=np.asarray(delays_ps,float)
    if d.shape!=(s.shape[-1],) or not np.all(np.isfinite(d)):
        raise ValueError("Specify one finite matched-line offset per port in ps")
    phase=np.exp(2j*np.pi*f[:,None]*d[None,:]*1e-12)
    return phase[:,:,None]*s*phase[:,None,:]


def _geometry(spec):
    board=Board(spec)
    inventory=board.inventory()
    if inventory["unmodeled"]:
        raise ValueError(f"Remove unmodeled features from the coupon: {inventory['unmodeled']}")
    board.build(set(inventory["named_nets"]))
    x0,y0,x1,y1=map(float,spec["bounds_mm"])
    if not (x1>x0 and y1>y0):
        raise ValueError("Expected xmin, ymin, xmax, ymax in mm.")
    box=sh.box(x0,y0,x1,y1)
    pitch=_positive(spec["mesh_mm"],"mesh_mm")
    tol=_positive(spec.get("curve_tolerance_mm",.003),"curve_tolerance_mm")
    holes=[]
    for via in board.barrels:
        if not box.intersects(via.bore):
            continue
        if not box.contains(via.bore):
            raise ValueError("Cut boundary intersects a drill.")
        holes.append((via,sh.set_precision(via.bore.simplify(tol),1e-6)))
    metal={}
    for key,shape in board.copper.items():
        p=shape.intersection(box)
        if p.area:
            # Reuse exactly the same ring on every foil and the vertical wall.
            drills=[(v,bore) for v,bore in holes if v.net==key[0] and key[1] in v.layers]
            for via,_ in drills:
                p=sh.union(p,via.bore,grid_size=1e-6)
            p=p.simplify(tol,preserve_topology=True)
            for _,bore in drills:
                if not p.contains(bore):
                    raise ValueError("Simplification removed the via annulus.")
                p=p.difference(bore)
            metal[key]=p
    for (net,layer),shape in metal.items():
        if any(k!=net and l==layer and shape.intersects(q) for (k,l),q in metal.items()):
            raise ValueError("Polygon simplification changed clearance. Reduce curve_tolerance_mm.")
    for layer,drills in board.holes.items():
        for drill in drills:
            if drill.intersects(box) and not any(drill.equals(v.bore) and layer in v.layers for v,_ in holes):
                raise ValueError("Unplated drill inside full-wave window is unsupported.")
    pieces=[(None,p) for p in [box,*metal.values(),*(b for _,b in holes)]]
    # Grid tiles add constraints only. The window already selects every face.
    for region in spec.get("refine",[]):
        a,b,c,d=map(float,region["bounds_mm"])
        step=_positive(region["pitch_mm"],"pitch_mm")
        if not (x0<=a<c<=x1 and y0<=b<d<=y1 and step<pitch):
            raise ValueError("Refinement must be inside the window with finer pitch.")
        nx,ny=int(np.ceil((c-a)/step)),int(np.ceil((d-b)/step))
        if nx*ny+len(pieces)>1200:
            raise ValueError("Too many refinement tiles for a local solve.")
        xs,ys=np.linspace(a,c,nx+1),np.linspace(b,d,ny+1)
        pieces.extend((None,sh.box(u,v,w,h)) for u,w in zip(xs,xs[1:]) for v,h in zip(ys,ys[1:]))
    xy,tri,_=_planar(pieces,{},pitch)
    if not np.allclose([*xy.min(axis=0),*xy.max(axis=0)],box.bounds,atol=2e-6,rtol=0):
        raise ValueError("Window coordinates failed mesh checks.")
    return board,metal,holes,xy,tri


def _volume(board,spec,xy,tri):
    # PEC sheets are placed at dielectric interfaces. Foil thickness is omitted.
    air=_positive(spec["air_mm"],"air_mm")
    subdivisions=spec.get("cells_per_ply",1)
    if type(subdivisions)!=int or not 1<=subdivisions<=8:
        raise ValueError("Use 1..8 cells per ply.")
    layers=board.layers
    z=[-air,0.]
    depths={layers[0]:0.}
    media=[dict(name="Air",er=1.,tan_delta=0.)]
    tags=[0]
    for upper,lower in zip(layers,layers[1:]):
        for ply in _dielectric(board,upper,lower,spec):
            z.extend(np.linspace(z[-1],z[-1]+ply["thickness_mm"],subdivisions+1)[1:])
            tags.extend([len(media)]*subdivisions)
            media.append(ply)
        depths[lower]=z[-1]
    z.append(z[-1]+air)
    tags.append(0)
    limit=34000 if len(spec.get("nets",[]))==16 else 24000
    if len(tags)*len(tri)*3>limit:
        raise ValueError(f"Preview limit of {limit} tetrahedra. Reduce the window or coarsen the mesh.")
    xyz=np.vstack([np.column_stack((xy,np.full(len(xy),h))) for h in z])
    rows=[]
    for ii in range(len(tags)):
        i,j,k=(tri+ii*len(xy)).T
        u,v,w=(tri+(ii+1)*len(xy)).T
        rows.extend([np.column_stack((i,j,k,w)),np.column_stack((i,j,v,w)),np.column_stack((i,u,v,w))])
    cells=np.vstack(rows)
    mesh=MeshTet((xyz*1e-3).T.copy(),cells.T.copy(),sort_t=False)
    return mesh,xyz,cells,depths,media,np.repeat(tags,3*len(tri))


def _boundaries(reference,mesh,xyz,cells,depths,tags,metal,holes):
    faces=xyz[mesh.facets.T]
    center=faces.mean(axis=1)
    planar=np.ptp(faces[:,:,2],axis=1)<1e-10
    pec=np.zeros(len(center),bool)
    coverage={}
    groups={'trace':[], 'plane':[], 'barrel':[]}
    for (net,layer),p in metal.items():
        ix=np.flatnonzero(planar & np.isclose(center[:,2],depths[layer],atol=1e-9,rtol=0))
        hit=ix[sh.contains_xy(p,*center[ix,:2].T)]
        a,b,c=faces[hit].transpose(1,0,2)
        area=np.linalg.norm(np.cross(b-a,c-a),axis=1).sum()/2
        if not len(hit) or abs(area/p.area-1)>1e-3:
            raise ValueError(f"Failed copper area check for {net} on {layer}. Refine polygon tolerance.")
        groups['plane' if net==reference else 'trace'].extend(hit)
        pec[hit]=True
        coverage[f"{layer} {net}"]=int(len(hit))
    centers=xyz[cells].mean(axis=1)
    barrels={}
    for via,bore in holes:
        above,below=[depths[via.layers[i]] for i in (0,-1)]
        inside=sh.contains_xy(bore,*centers[:,:2].T)&(centers[:,2]>above)&(centers[:,2]<below)
        if not inside.any():
            raise ValueError("Unresolved barrel")
        tags[inside]=0
        left,right=mesh.f2t
        wall=(right>=0)&(~planar)&(inside[left]!=inside[right])
        if not wall.any():
            raise ValueError("Missing barrel wall")
        groups['barrel'].extend(np.flatnonzero(wall))
        pec|=wall
        barrels[via.name]=int(wall.sum())
    return pec,coverage,barrels,center,faces,groups


def _infer_layers(spec,metal,layers,x):
    """Allow only one common strip layer and one continuous adjacent return."""
    _,lo,_,hi=spec["bounds_mm"]
    edge=sh.LineString([(x,lo),(x,hi)])
    choices=[]
    for i,layer in enumerate(layers):
        strips=[metal.get((n,layer),sh.Polygon()).intersection(edge) for n in spec["nets"]]
        if any(s.geom_type!="LineString" or not s.length for s in strips):
            continue
        for j in (i-1,i+1):
            if 0<=j<len(layers):
                plane=metal.get((spec["reference_net"],layers[j]),sh.Polygon())
                if all(plane.covers(s) for s in strips):
                    choices.append([layer,layers[j]])
    if len(choices)!=1:
        raise ValueError(f"Found {len(choices)} port layer choices at x={x}. Check bounds or set near_layers and far_layers.")
    return choices[0]


def _feeds(spec,mesh,basis,metal,depths,pec,center,faces,free):
    netlist=spec["nets"]
    ref=spec["reference_net"]
    n=len(netlist)
    if n not in (2,16) or len(set([*netlist,ref]))!=n+1:
        raise ValueError("Select two or sixteen distinct signal nets and a separate reference net.")
    x0,y0,x1,y1=spec["bounds_mm"]
    # Check actual connectivity of the marked PEC surfaces across the cutout.
    i,j,k=mesh.facets[:,pec]
    graph=coo_matrix((np.ones(2*len(i)),(np.r_[i,j],np.r_[j,k])),shape=(mesh.nvertices,)*2)
    labels=connected_components(graph,directed=False)[1]
    connections=[]
    columns=[]
    info=[]
    for x,end in [(x0,"near"),(x1,"far")]:
        signal,ground=spec[end+"_layers"]
        a,b=depths[signal],depths[ground]
        if a==b or any(min(a,b)<z<max(a,b) for z in depths.values()):
            raise ValueError("Port needs an adjacent reference layer")
        edge=sh.LineString([(x,y0),(x,y1)])
        for net in netlist:
            section=metal[(net,signal)].intersection(edge)
            if section.geom_type!="LineString" or not section.length:
                raise ValueError(f"{end} port needs one connected strip on {net}")
            if not metal[(ref,ground)].covers(section):
                raise ValueError(f"No continuous reference under {end} port on {net}")
            lo,hi=section.bounds[1::2]
            side=np.all(abs(faces[:,:,0]-x)<2e-6,axis=1)
            select=side&(center[:,1]>lo)&(center[:,1]<hi)&(center[:,2]>min(a,b))&(center[:,2]<max(a,b))
            ids=np.flatnonzero(select)
            if not len(ids) or pec[ids].any():
                raise ValueError("Invalid port surface.")
            a1,b1,c1=faces[ids].transpose(1,0,2)
            area=np.linalg.norm(np.cross(b1-a1,c1-a1),axis=1).sum()/2
            if not np.isclose(area,section.length*abs(a-b),rtol=1e-5):
                raise ValueError("Port area mismatch")
            vertices=np.unique(mesh.facets[:,ids])
            pair=[]
            for h in (a,b):
                nodes=vertices[np.abs(mesh.p[2,vertices]*1e3-h)<1e-8]
                groups=np.unique(labels[nodes])
                if len(groups)!=1:
                    raise ValueError("Port electrodes do not touch a continuous metal surface.")
                pair.append(int(groups[0]))
            connections.append(pair)
            feed=asm(vertical,FacetBasis(mesh,basis.elem,facets=ids))[free]
            columns.append(np.sign(b-a)*feed/(section.length*1e-3))
            info.append(dict(end=end,net=net,signal=signal,reference=ground,width_mm=section.length,
                             position_mm=[x,(lo+hi)/2,a],facets=len(ids)))
    sig,ret=np.array(connections).T
    if len(set(ret))!=1 or len(set(sig))!=n or not np.array_equal(sig[:n],sig[n:]) or ret[0] in sig:
        raise ValueError("Disconnected or shorted signal and return paths within the cutout.")
    return np.column_stack(columns),info


def _surfaces(spec,board,metal,groups,mesh,f):
    """Quadrature for each side of a zero-thickness sheet, including bore walls."""
    rho=_positive(spec.get("rho_ohm_m",1.724e-8),"rho_ohm_m")
    depth=np.sqrt(rho/(np.pi*f[0]*4e-7*np.pi))
    thickness=[_positive(board.thickness.get(layer),layer+" thickness") for _,layer in metal]
    if groups["barrel"]:
        thickness.append(_positive(spec.get("plating_mm"),"plating_mm"))
    if min(thickness)*1e-3 < 3*depth:
        raise ValueError("Foil and plating must be at least three skin depths at the lowest frequency.")
    surfaces={}
    overrides=spec.get("face_roughness",{})
    if not isinstance(overrides,dict) or set(overrides)-{"trace_top","trace_bottom","plane_top","plane_bottom"}:
        raise ValueError("Use trace_top, trace_bottom, plane_top or plane_bottom on routed sheets.")
    for label,ids in groups.items():
        if not ids:
            continue
        adjacent=mesh.f2t[:,ids].reshape(-1)
        if (adjacent<0).any():
            raise ValueError("Copper faces require dielectric or air on both sides.")
        a,b,c=mesh.p.T[mesh.facets[:,ids]]
        normals=np.cross(b-a,c-a)
        lengths=np.linalg.norm(normals,axis=1)
        normal=np.tile(normals/lengths[:,None],(2,1))
        area=np.tile(lengths/2,2)
        zs=surface_impedance(spec.get(label+"_roughness",{"model":"smooth"}),f,rho)
        if label!="barrel" and overrides:
            # Z increases into the KiCad stack, toward B.Cu.
            cell_z=mesh.p[2,mesh.t[:,adjacent]].mean(axis=0)
            upper=cell_z<np.tile(a[:,2],2)
            for side,mask in (("_top",upper),("_bottom",~upper)):
                key=label+side
                z=surface_impedance(overrides[key],f,rho) if key in overrides else zs
                surfaces[key]=(adjacent[mask],normal[mask],area[mask],z)
        else:
            surfaces[label]=(adjacent,normal,area,zs)
    return surfaces,surface_impedance({"model":"smooth"},f,rho)


def _perturb(basis,free,fields,surfaces,smooth,index,freq,z0):
    # Unit incident voltage at each port. Use the reciprocal bilinear form for
    # scattering and a Hermitian norm only for dissipated power.
    curl=[]
    vector=np.zeros(basis.N,complex)
    for column in fields.T:
        vector[free]=column
        curl.append(basis.interpolate(vector).curl[:,:,0].T)
    magnetic=np.stack(curl,axis=1)/(-2j*np.pi*freq*4e-7*np.pi)
    correction=np.zeros((fields.shape[1],)*2,complex)
    control=np.zeros_like(correction)
    fractions={}
    for label,(adjacent,normal,area,zs) in surfaces.items():
        current=np.cross(normal[:,None,:],magnetic[adjacent])
        weighted=current*np.sqrt(area)[:,None,None]
        gram=np.einsum("ijk,ilk->jl",weighted,weighted)
        correction+=z0/2*zs[index]*gram
        control+=z0/2*smooth[index]*gram
        differential=(weighted[:,0,:]-weighted[:,1,:])/np.sqrt(2)
        fractions[label]=float(z0*zs[index].real*np.sum(abs(differential)**2))
    if np.linalg.norm(correction,ord=2)>.05:
        raise ValueError("Conductor correction exceeds the small-perturbation limit.")
    return correction,control,fractions


def solve(spec,out=None,*,bank=False):
    if len(spec["nets"])!=(16 if bank else 2):
        raise ValueError("Use one pair in cutout or eight pairs in an osfp cutout section.")
    lossy=spec.get("conductor","pec")=="perturbation"
    if not lossy and (spec.get("conductor","pec")!="pec" or any(k in spec for k in
            ("trace_roughness","plane_roughness","barrel_roughness","rho_ohm_m","plating_mm","face_roughness"))):
        raise ValueError("Default PEC omits metal loss. Choose conductor = perturbation to specify copper.")
    if "include_mask" in spec:
        raise ValueError("Routed solder mask is unsupported.")
    f=_frequencies(spec)
    if not 2<=len(f)<=101 or f[0]<=0:
        raise ValueError("Use 2..101 positive frequencies.")
    z0=_positive(spec.get("z0_ohm",50),"z0_ohm")
    board,metal,holes,xy,tri=_geometry(spec)
    mesh,xyz,cells,depths,media,tags=_volume(board,spec,xy,tri)
    pec,coverage,barrels,center,faces,groups=_boundaries(spec['reference_net'],mesh,xyz,cells,depths,tags,metal,holes)
    basis=Basis(mesh,ElementTetN1())
    free=basis.complement_dofs(basis.get_dofs(facets=np.flatnonzero(pec)))
    edge_limit=36000 if bank else 17000
    if len(free)>edge_limit:
        raise ValueError(f"Mesh has {len(free)} edges. Reduce mesh size below {edge_limit} unconstrained edges for local direct solve.")
    spec=dict(spec)
    for end,x in zip(("near","far"),spec["bounds_mm"][::2]):
        if end+"_layers" not in spec:
            spec[end+"_layers"]=_infer_layers(spec,metal,board.layers,x)
    G,ports=_feeds(spec,mesh,basis,metal,depths,pec,center,faces,free)
    K=asm(stiffness,basis)[free][:,free]
    terms=[]
    for i,mat in enumerate(media):
        ids=np.flatnonzero(tags==i)
        eps=mat["er"]*_relative_eps(mat,mat["er"],mat["tan_delta"],f)
        terms.append((asm(mass,basis.with_elements(ids))[free][:,free],eps))
    load=csc_matrix(G)@csc_matrix(G.T)
    controls=[]
    losses=[]
    if lossy:
        surfaces,smooth=_surfaces(spec,board,metal,groups,mesh,f)
    peak_nnz=0
    residual=[]
    samples=[]
    for i,freq in enumerate(f):
        k=2*np.pi*freq/299792458.
        drive=2j*np.pi*freq*4e-7*np.pi/z0
        A=(K-k*k*sum(m*eps[i] for m,eps in terms)+drive*load).tocsc()
        rhs=2*drive*G
        factor=splu(A,permc_spec="MMD_AT_PLUS_A")
        peak_nnz=max(peak_nnz,factor.nnz)
        fields=factor.solve(rhs)
        del factor
        sample=G.T@fields-np.eye(G.shape[1])
        if lossy:
            change,baseline,fraction=_perturb(basis,free,fields,surfaces,smooth,i,freq,z0)
            controls.append(sample+baseline)
            losses.append(fraction)
            sample+=change
        samples.append(sample)
        residual.append(float(np.linalg.norm(A@fields-rhs)/np.linalg.norm(rhs)))
        if i==0 and out is not None:
            import meshio
            vector=np.zeros(basis.N,complex)
            vector[free]=(fields[:,0]-fields[:,1])/np.sqrt(2)
            electric=basis.interpolate(vector).mean(axis=-1).T
            meshio.write_points_cells(Path(out)/"field.vtu",xyz,[("tetra",cells)],
                cell_data={"material_id":[tags],"E_real_V_m":[electric.real],"E_imag_V_m":[electric.imag]})
    delays=spec.get("remove_delay_ps",[0]*G.shape[1])
    s=shift_reference(np.array(samples),f,delays)
    result=dict(frequency_hz=f.tolist(),s_real=s.real.tolist(),s_imag=s.imag.tolist(),z0_ohm=z0,
                field_frequency_hz=float(f[0]),window_mm=spec["bounds_mm"],dielectrics=media,
                mesh=dict(peak_factor_nnz=peak_nnz,tetrahedra=len(cells),free_edges=len(free),copper_facets=coverage,barrel_facets=barrels,
                          material_ids={i:m["name"] for i,m in enumerate(media)}),
                ports=ports,removed_delay_ps=delays,max_relative_residual=max(residual),
                warnings=["Experimental cutout with PEC sheets and drill-wall barrels. Foil thickness, plating loss, mask and roughness are omitted.",
                          "Magnetic outer walls and local lumped feeds affect reflection. Sweep window and mesh before relying on results.",
                          "Matched delay removal shifts phase only. It does not correct port mismatch."])

    if lossy:
        control=shift_reference(np.asarray(controls),f,delays)
        result.update(conductor_model="First-order surface impedance",loss_fractions=losses,
                      smooth_real=control.real.tolist(),smooth_imag=control.imag.tolist(),
                      rho_ohm_m=spec.get("rho_ohm_m",1.724e-8),
                      roughness={k:spec.get("face_roughness",{}).get(k,spec.get(k.split("_")[0]+"_roughness",{"model":"smooth"})) for k in surfaces})
        result["warnings"][0]="First-order metal loss from PEC fields on both sheet faces. No foil volume, edge walls, field redistribution or mask. Check mesh sensitivity."
    return result
