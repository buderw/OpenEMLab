"""Multiport driven Maxwell solution on a layered KiCad cutout, exp(+jwt)."""
from pathlib import Path
import numpy as np
import shapely as sh
from scipy.sparse import csc_matrix, coo_matrix, bmat, eye
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import splu
from skfem import MeshTet, Basis, FacetBasis, ElementTetN1, LinearForm, asm
from .board import Board, _positive
from .solid import _planar
from .routes import _dielectric
from .materials import _relative_eps, surface_impedance
from .wave import stiffness, mass
from .pair import _frequencies


class MeshLimitError(ValueError):
    """The requested mesh exceeds the direct solve budget."""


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


def _anchored_grid(pieces,box,pitch):
    """Fill gaps between terminal features by bisection, retaining earlier Y lines."""
    x0,y0,x1,y1=box.bounds
    anchors={y0,y1}
    for x in (x0,x1):
        edge=sh.LineString([(x,y0),(x,y1)])
        for _,shape in pieces:
            crossing=shape.intersection(edge)
            for part in sh.get_parts(crossing):
                if not part.is_empty:
                    anchors.update(part.bounds[1::2])
    anchors=sorted(anchors)
    nx=max(1,int(np.ceil((x1-x0)/pitch-1e-10)))
    grid=list(anchors)
    for a,b in zip(anchors,anchors[1:]):
        count=2**max(0,int(np.ceil(np.log2((b-a)/pitch)-1e-10)))
        if (count+len(grid)-2)*nx>4000:
            raise MeshLimitError("Anchored grid too dense. Increase mesh_mm.")
        grid.extend(np.linspace(a,b,count+1)[1:-1])
    pieces.extend((None,sh.box(x0,y0,x1,y)) for y in grid if y0<y<y1)
    pieces.extend((None,sh.box(x0,y0,x,y1)) for x in np.linspace(x0,x1,nx+1)[1:-1])


def _via_mesh(xy,tri,holes,settings,box):
    """Bisect the longest edges of triangles near drilled barrels, including both neighbors."""
    required={"margin_mm","passes"}
    if not isinstance(settings,dict) or not required<=set(settings)<=required|{"target_mm"}:
        raise ValueError("via_refine requires margin_mm and passes.")
    margin=_positive(settings["margin_mm"],"via_refine margin_mm")
    target=_positive(settings["target_mm"],"via_refine target_mm") if "target_mm" in settings else 0
    passes=settings["passes"]
    if type(passes)!=int or not 1<=passes<=5:
        raise ValueError("Use 1 to 5 via refinement passes.")
    zones=[]
    for via,_ in holes:
        radius=max([via.drill,*via.pad_diameters_mm.values()])/2
        for drill in via.backdrills:
            radius=max(radius,drill["diameter_mm"]/2)
        zones.append(sh.Point(via.center).buffer(radius+margin))
    if not zones:
        return xy,tri
    zone=sh.union_all(zones)
    if not sh.contains_properly(box,zone):
        raise ValueError("Via refinement reaches a boundary. Widen the cutout or reduce margin_mm.")
    sh.prepare(zone)
    return _bisect(xy,tri,target,passes,zone)


def _bisect(xy,tri,target,passes,zone=None,*,selected=None):
    """Conforming refinement without cutting copper with a background grid."""
    for _ in range(passes):
        active=tri if zone is None else tri[sh.intersects(zone,sh.polygons(xy[tri]))]
        if selected is not None:
            active=tri[selected]
        edges=active[:,[[0,1],[1,2],[0,2]]]
        lengths=np.linalg.norm(xy[edges[:,:,0]]-xy[edges[:,:,1]],axis=2)
        marked=edges[np.arange(len(edges)),lengths.argmax(axis=1)]
        marked=np.unique(marked[lengths.max(axis=1)>target],axis=0)
        if not len(marked):
            break
        # Keep the two terminal meshes intact even on coarse bordering cells.
        if zone is not None:
            x=xy[marked,0]
            marked=marked[~((x[:,0]==x[:,1]) & np.isin(x[:,0],(xy[:,0].min(),xy[:,0].max())))]
        if not len(marked):
            raise ValueError("No interior edges for local via refinement.")
        if len(tri)+2*len(marked)>11000:
            raise MeshLimitError("Mesh refinement exceeds the planar triangle budget.")
        mid={tuple(edge):i+len(xy) for i,edge in enumerate(marked)}
        # Split each original edge once in both incident triangles. Process
        # longer diagonals first to limit skew in multiply marked cells.
        cells=[]
        for a,b,c in tri:
            parts=[(a,b,c)]
            cuts=[e for e in ((a,b),(b,c),(a,c)) if e in mid]
            for u,v in sorted(cuts,key=lambda e:np.linalg.norm(xy[e[0]]-xy[e[1]]),reverse=True):
                cell=next(t for t in parts if u in t and v in t)
                parts.remove(cell)
                w=next(i for i in cell if i!=u and i!=v)
                m=mid[u,v]
                parts.extend(((u,m,w),(m,v,w)))
            cells.extend(parts)
        xy=np.vstack((xy,xy[marked].mean(axis=1)))
        # Same coordinate-based prism diagonals as the original extrusion.
        order=np.lexsort((xy[:,1],xy[:,0]))
        xy=xy[order]
        tri=np.sort(np.argsort(order)[cells],axis=1)
    return xy,tri


def _geometry(spec):
    board=Board(spec,allow_slots=True)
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
            drills=[(v,bore) for v,bore in holes if v.net==key[0] and key[1] in v.land_layers]
            if drills:
                p=sh.union_all([p,*(via.bore for via,_ in drills)],grid_size=1e-6)
            p=p.simplify(tol,preserve_topology=True)
            if drills:
                distinct={}
                for via,bore in drills:
                    if via.center in distinct:
                        prior,other=distinct[via.center]
                        if (not other.equals(bore) or set(prior.layers)&set(via.layers)!={key[1]}
                                or prior.layers[-1]!=via.layers[0] and via.layers[-1]!=prior.layers[0]):
                            raise ValueError("Overlapping or incompatible stacked barrels.")
                    distinct[via.center]=(via,bore)
                bores=[bore for _,bore in distinct.values()]
                sh.prepare(p)
                if not np.all(sh.contains(p,bores)):
                    raise ValueError("Simplification removed the via annulus.")
                rings=sh.union_all(bores,grid_size=1e-6)
                if len(sh.get_parts(rings))!=len(bores):
                    raise ValueError("Overlapping drill bores in cutout.")
                p=p.difference(rings)
            metal[key]=p
    for (net,layer),shape in metal.items():
        if any(k!=net and l==layer and shape.intersects(q) for (k,l),q in metal.items()):
            raise ValueError("Polygon simplification changed clearance. Reduce curve_tolerance_mm.")
    board.npth_window=[]
    for drill in board.unplated:
        if not drill.intersects(box):
            continue
        if not box.contains(drill) or any(drill.intersects(v.bore) for v,_ in holes):
            raise ValueError("Unplated hole crosses the window or a via.")
        if any(drill.distance(p)<2e-6 for p in metal.values()):
            raise ValueError("Unplated holes need clearance from copper.")
        board.npth_window.append(sh.set_precision(drill.simplify(tol),1e-6))
    known={(layer,id(v.bore)) for v,_ in holes for layer in v.layers}
    known.update((layer,id(h)) for h in board.unplated for layer in board.layers)
    for layer,drills in board.holes.items():
        for drill in drills:
            if (layer,id(drill)) in known:
                continue
            if drill.intersects(box) and not any(layer in v.layers and drill.equals(v.hole_on(layer)) for v,_ in holes):
                raise ValueError("Unplated drill inside full-wave window is unsupported.")
    unstructured=spec.get("volume_mesher","extruded")=="gmsh"
    if spec.get("volume_mesher","extruded") not in ("extruded","gmsh"):
        raise ValueError("Choose extruded or gmsh volume_mesher.")
    if unstructured and "via_refine" in spec:
        raise ValueError("via_refine requires the extruded mesher.")
    anchored=spec.get("anchor_grid",False)
    if type(anchored)!=bool or anchored and unstructured:
        raise ValueError("anchor_grid requires a boolean and the extruded mesher.")
    if unstructured and (spec.get("finite_foil") or "edge_refinement_mm" in spec):
        raise ValueError("Gmsh requires sheet copper. Use refine boxes instead of edge_refinement_mm.")
    pieces=[(None,p) for p in [box,*metal.values(),*board.npth_window,*(b for _,b in holes)]]
    for via,_ in holes:
        for bore in via.backdrill_bores:
            if not box.contains(bore):
                raise ValueError("Cut boundary intersects backdrill.")
            pieces.append((None,bore))
    # Align transverse refinement with strip edges at both end planes.
    span=spec.get("port_strip_mm")
    if "port_strip_mm" in spec:
        span=_positive(span,"port_strip_mm")
        if "edge_refinement_mm" not in spec or 2*span>=x1-x0:
            raise ValueError("port_strip_mm needs edge_refinement_mm and two disjoint end regions.")
    if "edge_refinement_mm" in spec:
        offsets=spec["edge_refinement_mm"]
        if not isinstance(offsets,list) or not 1<=len(offsets)<=8:
            raise ValueError("Use 1..8 positive edge offsets.")
        ys=set()
        for x in (x0,x1):
            if span:
                ys=set()
            edge=sh.LineString([(x,y0),(x,y1)])
            for (net,_),shape in metal.items():
                if net not in spec["nets"]:
                    continue
                crossing=edge.intersection(shape)
                if crossing.geom_type!="LineString" or not crossing.length:
                    continue
                for y in crossing.bounds[1::2]:
                    for distance in offsets:
                        step=_positive(distance,"edge refinement offset")
                        ys.update([round(y-step,6),round(y+step,6)])
            if span:
                a,b=(x0,x0+span) if x==x0 else (x1-span,x1)
                pieces.extend((None,sh.box(a,y0,b,y)) for y in sorted(ys) if y0<y<y1)
        if not span:
            pieces.extend((None,sh.box(x0,y0,x1,y)) for y in sorted(ys) if y0<y<y1)
    # Grid tiles add constraints only. The window already selects every face.
    for region in spec.get("refine",[]):
        a,b,c,d=map(float,region["bounds_mm"])
        step=_positive(region["pitch_mm"],"pitch_mm")
        if not (x0<=a<c<=x1 and y0<=b<d<=y1 and step<pitch):
            raise ValueError("Refinement must be inside the window with finer pitch.")
        if unstructured:
            continue
        if "z_mm" in region:
            raise ValueError("Local z_mm refinement requires volume_mesher=gmsh.")
        nx,ny=int(np.ceil((c-a)/step)),int(np.ceil((d-b)/step))
        if nx*ny+len(pieces)>1200:
            raise ValueError("Too many refinement tiles for a local solve.")
        xs,ys=np.linspace(a,c,nx+1),np.linspace(b,d,ny+1)
        pieces.extend((None,sh.box(u,v,w,h)) for u,w in zip(xs,xs[1:]) for v,h in zip(ys,ys[1:]))
    bisect=spec.get("bisect_mesh",False)
    if type(bisect)!=bool or bisect and (unstructured or anchored):
        raise ValueError("bisect_mesh requires an extruded mesh without anchor_grid.")
    if unstructured:
        return board,metal,holes,None,None
    if anchored:
        _anchored_grid(pieces,box,pitch)
    xy,tri,_=_planar(pieces,{},pitch,background=not (anchored or bisect))
    if bisect:
        xy,tri=_bisect(xy,tri,pitch,40)
        if np.max(np.linalg.norm(xy[tri]-xy[np.roll(tri,1,axis=1)],axis=2))>pitch*(1+1e-10):
            raise MeshLimitError("Could not reach the requested bisection pitch.")
    if not np.allclose([*xy.min(axis=0),*xy.max(axis=0)],box.bounds,atol=2e-6,rtol=0):
        raise ValueError("Window coordinates failed mesh checks.")
    if "via_refine" in spec:
        xy,tri=_via_mesh(xy,tri,holes,spec["via_refine"],box)
    return board,metal,holes,xy,tri


def _tip(via,depths,drill=None):
    drill=drill or via.backdrill
    stop=drill["stop_layer"]
    sign=1 if drill["from_layer"]==via.layers[-1] else -1
    adjacent=via.layers[via.layers.index(stop)+sign]
    if drill["stub_mm"]>=abs(depths[adjacent]-depths[stop]):
        raise ValueError("Residual barrel reaches the next sheet in the cutout model.")
    return depths[stop]+sign*drill["stub_mm"]


def _volume(board,spec,xy,tri,metal=None,holes=None,*,extra_z=()):
    # Depth denotes the upper face, or the sheet position for zero thickness.
    air=_positive(spec["air_mm"],"air_mm")
    subdivisions=spec.get("cells_per_ply",1)
    if type(subdivisions)!=int or not 1<=subdivisions<=8:
        raise ValueError("Use 1..8 cells per ply.")
    layers=board.layers
    air_cells=spec.get("air_cells",1)
    if type(air_cells)!=int or not 1<=air_cells<=16:
        raise ValueError("Use 1..16 air_cells on each side.")
    dz=spec.get("max_dielectric_step_mm")
    if "max_dielectric_step_mm" in spec:
        dz=_positive(dz,"max_dielectric_step_mm")
    z=list(np.linspace(-air,0.,air_cells+1))
    depths={}
    media=[dict(name="Air",er=1.,tan_delta=0.)]
    tags=[0]*air_cells
    foils=spec.get("_foil",{})
    grading=spec.get("ply_grading","uniform")
    if grading not in ("uniform","cosine"):
        raise ValueError("Use uniform or cosine ply_grading.")
    if dz and grading!="uniform":
        raise ValueError("max_dielectric_step_mm requires uniform grading.")
    for i,layer in enumerate(layers):
        depths[layer]=z[-1]
        if layer in foils:
            z.append(z[-1]+foils[layer])
            fill=spec.get("foil_fill",{}).get(layer)
            if fill is None:
                if i not in (0,len(layers)-1):
                    raise ValueError("Specify foil_fill er and tan_delta for each internal copper layer.")
                tags.append(0)
            else:
                er=_positive(fill["er"],"foil fill er")
                df=float(fill["tan_delta"])
                if not np.isfinite(df) or df<0 or er<1:
                    raise ValueError("Invalid foil fill.")
                tags.append(len(media))
                media.append(dict(name=layer+" fill",er=er,tan_delta=df))
        if i+1<len(layers):
            for ply in _dielectric(board,layer,layers[i+1],spec):
                thickness=ply["thickness_mm"]
                if dz and thickness>32*dz:
                    raise ValueError("max_dielectric_step_mm requires more than 32 cells in a ply.")
                count=max(subdivisions,int(np.ceil(thickness/dz))) if dz else subdivisions
                intervals=np.linspace(0.,1.,count+1)[1:]
                if grading=="cosine":
                    intervals=(1-np.cos(np.pi*intervals))/2
                z.extend(z[-1]+thickness*intervals)
                tags.extend([len(media)]*count)
                media.append(ply)
    # Only the extruded mesh needs a global slice at each residual tip.
    window=sh.box(*spec["bounds_mm"])
    tip_vias=() if spec.get("volume_mesher")=="gmsh" else board.barrels
    for via in tip_vias:
        if not via.backdrill or via.layers[0] not in depths or not window.intersects(via.bore):
            continue
        for drill in via.backdrills:
            tip=_tip(via,depths,drill)
            where=int(np.searchsorted(z,tip))
            if not np.isclose(z[where],tip,rtol=0,atol=1e-10):
                z.insert(where,tip)
                tags.insert(where,tags[where-1])
    z.extend(z[-1]+np.linspace(0.,air,air_cells+1)[1:])
    tags.extend([0]*air_cells)
    if "z_pml" in spec:
        from .pml import settings
        depth,_,count=settings(spec["z_pml"])
        z=[*np.linspace(z[0]-depth,z[0],count+1)[:-1],*z,*np.linspace(z[-1],z[-1]+depth,count+1)[1:]]
        tags=[0]*count+tags+[0]*count
    for plane in extra_z:
        pos=int(np.searchsorted(z,plane))
        if not 0<pos<len(z) or min(plane-z[pos-1],z[pos]-plane)<1e-10:
            raise ValueError("Vertical refinement produced a degenerate slab.")
        z.insert(pos,plane)
        tags.insert(pos,tags[pos-1])
    limit=34000 if len(spec.get("nets",[]))>2 else 24000
    if spec.get("large_mesh"):
        limit=65000
    ceiling=300000 if spec.get("large_mesh") else limit
    limit=spec.get("max_tetrahedra",limit)
    if type(limit)!=int or not 1<=limit<=ceiling:
        raise ValueError(f"max_tetrahedra must be an integer from 1 through {ceiling}.")
    if spec.get("volume_mesher")=="gmsh":
        from .unstructured import generate
        xyz,cells,regions=generate(spec,z,depths,metal,holes,limit,getattr(board,"npth_window",()))
        mesh=MeshTet((xyz*1e-3).T.copy(),cells.T.copy(),sort_t=False)
        outer=xyz[mesh.facets[:,mesh.boundary_facets()].T]
        low=np.array([*spec["bounds_mm"][:2],z[0]])
        high=np.array([*spec["bounds_mm"][2:],z[-1]])
        if not np.all(np.any(np.all(abs(outer-low)<1e-8,axis=1)|np.all(abs(outer-high)<1e-8,axis=1),axis=1)):
            raise ValueError("Nonconforming Gmsh interior interface.")
        return mesh,xyz,cells,depths,media,np.asarray(tags)[regions]
    if len(tags)*len(tri)*3>limit:
        raise MeshLimitError(f"Preview limit of {limit} tetrahedra. Requested {len(tags)*len(tri)*3}. Reduce the window or coarsen the mesh.")
    xyz=np.vstack([np.column_stack((xy,np.full(len(xy),h))) for h in z])
    rows=[]
    for ii in range(len(tags)):
        i,j,k=(tri+ii*len(xy)).T
        u,v,w=(tri+(ii+1)*len(xy)).T
        rows.extend([np.column_stack((i,j,k,w)),np.column_stack((i,j,v,w)),np.column_stack((i,u,v,w))])
    cells=np.vstack(rows)
    mesh=MeshTet((xyz*1e-3).T.copy(),cells.T.copy(),sort_t=False)
    return mesh,xyz,cells,depths,media,np.repeat(tags,3*len(tri))


def _quality(xyz,cells,tags):
    """Scale-free tetrahedron mean ratio, one for a regular tetrahedron."""
    points=xyz[cells]
    volume=abs(np.linalg.det(points[:,1:]-points[:,:1]))/6
    edges=sum(np.sum((points[:,i]-points[:,j])**2,axis=1)
              for i in range(4) for j in range(i))
    if not np.isfinite(volume).all() or np.any(volume<=0):
        raise ValueError("Degenerate volume mesh.")
    ratio=12*(3*volume)**(2/3)/edges
    active=np.flatnonzero(tags>=0)
    if not len(active):
        raise ValueError("No field cells in the cutout.")
    worst=active[ratio[active].argmin()]
    stats=dict(minimum=float(ratio[worst]),percentile_05=float(np.percentile(ratio[active],5)),
               median=float(np.median(ratio[active])),worst_cell=int(worst),
               worst_center_mm=points[worst].mean(axis=0).tolist())
    return ratio,stats


def _via_materials(spec,board,holes,media):
    models=spec.get("via_models",{})
    if not isinstance(models,dict) or set(models)-{v.name for v in board.barrels}:
        raise ValueError("via_models must map existing barrel names to fill and cap settings.")
    if models and (spec.get("finite_foil") or spec.get("reduce_to_reference_planes")):
        raise ValueError("Via fills and caps require a full sheet stack.")
    resolved={}
    for via,_ in holes:
        if via.name not in models:
            continue
        model=models[via.name]
        if not isinstance(model,dict) or set(model)-{"fill","er","tan_delta","cap_layers","diameters_mm"}:
            raise ValueError("Unknown via model option.")
        fill=model.get("fill","air")
        caps=model.get("cap_layers",[])
        if (not isinstance(caps,list) or len(set(caps))!=len(caps)
                or not set(caps)<={via.layers[0],via.layers[-1]} or not set(caps)<=set(via.land_layers)
                or via.backdrill or via.name in spec.get("open_return_barrels",[])):
            raise ValueError("Use intact barrels with caps on retained end lands.")
        if fill=="resin":
            if not {"er","tan_delta"}<=model.keys():
                raise ValueError("Specify resin er and tan_delta.")
            er=_positive(model["er"],"resin er")
            loss=float(model["tan_delta"])
            if er<1 or not 0<=loss<=1:
                raise ValueError("Invalid resin dielectric.")
            index=len(media)
            media.append(dict(name=via.name+" resin",er=er,tan_delta=loss))
        elif fill in ("copper","air") and not set(model)&{"er","tan_delta"}:
            index=-1 if fill=="copper" else 0
        else:
            raise ValueError("Choose air, copper or resin with dielectric properties.")
        resolved[via.name]=(index,caps)
    return resolved


def _taper(spec,holes,depths,xyz,cells,mesh):
    """Contract nodes inside each bore after marking material and PEC interfaces."""
    original=xyz.copy()
    diameters={}
    shared={}
    for via,bore in holes:
        model=spec["via_models"].get(via.name,{})
        sizes=model.get("diameters_mm",[via.drill,via.drill])
        if (not isinstance(sizes,list) or len(sizes)!=2
                or any(type(d) not in (int,float) or not 0<d<=via.drill for d in sizes)
                or max(sizes)!=via.drill):
            raise ValueError("diameters_mm needs positive top and bottom diameters with maximum equal to drill.")
        low,high=[depths[via.layers[i]] for i in (0,-1)]
        for height,d in zip((low,high),sizes):
            if shared.setdefault((via.center,height),d)!=d:
                raise ValueError("Stacked taper diameters must match at shared lands.")
        if sizes[0]==sizes[1]:
            continue
        if spec.get("volume_mesher","extruded")!="extruded" or spec.get("adaptive_mesh"):
            raise ValueError("Use a fixed extruded mesh for tapered vias.")
        # Bore-wall nodes and interior plug vertices move together. The
        # surrounding land stretches inward, preserving shared mesh facets.
        z=original[:,2]
        ids=np.flatnonzero((z>=low-1e-9)&(z<=high+1e-9)&
                           sh.intersects_xy(bore.buffer(1e-7),*original[:,:2].T))
        ratio=np.interp(z[ids],[low,high],sizes)/via.drill
        xyz[ids,:2]=via.center+(original[ids,:2]-via.center)*ratio[:,None]
        diameters[via.name]=sizes
    if diameters:
        def signed(points):
            tet=points[cells]
            return np.linalg.det(tet[:,1:]-tet[:,:1])
        if np.any(signed(original)*signed(xyz)<=0):
            raise ValueError("Taper inverted elements. Refine bore and dielectric layers.")
        updated=MeshTet((xyz*1e-3).T.copy(),cells.T.copy(),sort_t=False)
        if not np.array_equal(updated.facets,mesh.facets):
            raise ValueError("Taper changed mesh topology.")
        mesh=updated
    return mesh,diameters


def _boundaries(reference,mesh,xyz,cells,depths,tags,metal,holes,foils,open_returns=(),models=None):
    if not isinstance(open_returns,(tuple,list)) or not all(isinstance(v,str) for v in open_returns):
        raise ValueError("open_return_barrels must list reference via names")
    valid={v.name for v,_ in holes if v.net==reference and not v.backdrill}
    if len(set(open_returns))!=len(open_returns) or set(open_returns)-valid:
        raise ValueError("Use distinct, non-backdrilled reference via names in the window")
    faces=xyz[mesh.facets.T]
    center=faces.mean(axis=1)
    planar=np.ptp(faces[:,:,2],axis=1)<1e-10
    pec=np.zeros(len(center),bool)
    coverage={}
    groups={'trace':[], 'plane':[], 'barrel':[]}
    centers=xyz[cells].mean(axis=1)
    if foils:
        groups["foil_cells"]=np.zeros(len(cells),np.int8)
    for (net,layer),p in metal.items():
        ix=np.flatnonzero(planar & np.isclose(center[:,2],depths[layer],atol=1e-9,rtol=0))
        hit=ix[sh.contains_xy(p,*center[ix,:2].T)]
        a,b,c=faces[hit].transpose(1,0,2)
        area=np.linalg.norm(np.cross(b-a,c-a),axis=1).sum()/2
        if not len(hit) or abs(area/p.area-1)>1e-3:
            raise ValueError(f"Failed copper area check for {net} on {layer}. Refine polygon tolerance.")
        groups['plane' if net==reference else 'trace'].extend(hit)
        pec[hit]=True
        if foils:
            top=depths[layer]
            ix=np.flatnonzero((centers[:,2]>top)&(centers[:,2]<top+foils[layer]))
            copper=ix[sh.contains_xy(p,*centers[ix,:2].T)]
            hit=np.unique(mesh.t2f[:,copper])
            # Eliminate every edge of every solid PEC cell, including walls.
            pec[hit]=True
            tags[copper]=-1
            groups["foil_cells"][copper]=1 if net==reference else 2
        coverage[f"{layer} {net}"]=int(len(hit))
    barrels={}
    for via,bore in holes:
        above,below=[depths[via.layers[i]] for i in (0,-1)]
        below+=foils.get(via.layers[-1],0.)
        for drill,counterbore in zip(via.backdrills,via.backdrill_bores):
            tip=_tip(via,depths,drill)
            entry=depths[drill["from_layer"]]
            counter=sh.contains_xy(counterbore,*centers[:,:2].T)
            tags[counter&(centers[:,2]>min(tip,entry))&(centers[:,2]<max(tip,entry))]=0
            if entry==above:
                above=tip
            else:
                below=tip
        inside=sh.contains_xy(bore,*centers[:,:2].T)&(centers[:,2]>above)&(centers[:,2]<below)
        if not inside.any():
            raise ValueError("Unresolved barrel")
        material,caps=(models or {}).get(via.name,(0,[]))
        tags[inside]=material
        left,right=mesh.f2t
        if material==-1:
            # Eliminate every field DOF in the solid conductive plug.
            pec[np.unique(mesh.t2f[:,inside])]=True
            caps=[via.layers[0],via.layers[-1]]
        for layer in caps:
            ids=np.flatnonzero(planar & (abs(center[:,2]-depths[layer])<1e-9))
            cover=ids[sh.contains_xy(bore,*center[ids,:2].T)]
            if not len(cover):
                raise ValueError("Unresolved cap on "+via.name)
            group="plane" if via.net==reference else "trace"
            groups[group].extend(cover)
            pec[cover]=True
            coverage[layer+" "+via.name+" cap"]=int(len(cover))
        wall=(right>=0)&(~planar)&(inside[left]!=inside[right])
        if not wall.any():
            raise ValueError("Missing barrel wall")
        p,q,r=faces[wall].transpose(1,0,2)
        measured=np.linalg.norm(np.cross(q-p,r-p),axis=1).sum()/2
        if not np.isclose(measured,bore.length*(below-above),rtol=1e-4,atol=1e-9):
            raise ValueError("Incomplete barrel wall. Check bore alignment and mesh.")
        if via.name in open_returns:
            # Preserve the air bore, pads, mesh, and all plane apertures.
            barrels[via.name]=0
            continue
        groups['barrel'].extend(np.flatnonzero(wall))
        pec|=wall
        barrels[via.name]=int(wall.sum())
    if models:
        for label in ("trace","plane"):
            # Shared stacked caps are internal and carry no exposed surface loss.
            groups[label]=[i for i in sorted(set(groups[label])) if not np.all(tags[mesh.f2t[:,i]]==-1)]
    if foils:
        groups["foil_cells"][tags!=-1]=0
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
    if len(choices)==2 and choices[0][0]==choices[1][0] and spec.get("port_mode")!="single":
        return [*choices[0],choices[1][1]]
    if len(choices)!=1:
        raise ValueError(f"Found {len(choices)} port layer choices at x={x}. Check bounds or set near_layers and far_layers.")
    return choices[0]


def _audit_port(history, selected, tolerance):
    """Worst relative static impedance change over arbitrary terminal currents."""
    from scipy.linalg import eigvalsh
    target=np.asarray(history[-1]["impedance_ohm"])
    def change(row):
        return float(max(abs(eigvalsh(np.asarray(row["impedance_ohm"]),target)-1)))
    shift=change(history[selected])
    tail=change(history[-2])
    result=dict(selected_level=selected,probe_level=len(history)-1,probe_triangles=history[-1]["triangles"],
                max_relative_change=shift,last_relative_change=tail,tolerance=tolerance,
                within_tolerance=bool(max(shift,tail)<=tolerance))
    if len(target)==2:
        result.update(selected_diff_ohm=history[selected]["differential_ohm"],
                      probe_diff_ohm=history[-1]["differential_ohm"])
    return result


def _feeds(spec,mesh,basis,metal,depths,pec,center,faces,free,tags,media,*,open_end=False,board=None):
    from .portfield import project
    netlist=spec["nets"]
    ref=spec["reference_net"]
    n=len(netlist)
    if not 1<=n<=32 or len(set([*netlist,ref]))!=n+1:
        raise ValueError("Select 1 to 32 distinct signal nets and a separate reference net.")
    x0,y0,x1,y1=spec["bounds_mm"]
    i,j,k=mesh.facets[:,pec]
    graph=coo_matrix((np.ones(2*len(i)),(np.r_[i,j],np.r_[j,k])),shape=(mesh.nvertices,)*2)
    labels=connected_components(graph,directed=False)[1]
    signals=[]
    returns=[]
    wave=[]
    columns=[]
    info=[]
    foils=spec.get("_foil",{})
    levels=spec.get("port_refinements",0)
    local=spec.get("local_port_mesh",False)
    auto_levels=levels=="auto"
    if auto_levels:
        if "port_audit" in spec:
            raise ValueError("Automatic port_refinements already performs a level 2 to 3 audit.")
        levels=2
    if type(local)!=bool or type(levels) is not int or not 0<=levels<=(7 if local else 3):
        raise ValueError("port_refinements must be 'auto' or an integer from 0 through 3 (7 with local_port_mesh).")
    audit=spec.get("port_audit")
    if "port_audit" in spec:
        if not isinstance(audit,dict) or set(audit)!={"levels","max_relative_change"}:
            raise ValueError("port_audit requires levels and max_relative_change.")
        if type(audit["levels"])!=int or not levels<audit["levels"]<=(7 if local else 3):
            raise ValueError("port_audit levels must exceed port_refinements and respect the port mesh limit.")
        tolerance=_positive(audit["max_relative_change"],"port_audit max_relative_change")
    mode=spec.get("port_mode","auto")
    if mode not in ("auto","single","split","quasi_tem","wave"):
        raise ValueError("Choose auto, single, split, quasi_tem or wave port_mode.")
    ends=[(x0,"near")] if open_end else [(x0,"near"),(x1,"far")]
    extra=spec.get("far_branch_layers",[])
    if (not isinstance(extra,list) or len(extra)>3 or
            any(not isinstance(row,list) or len(row) not in (2,3) or
                any(not isinstance(l,str) or l not in depths for l in row) for row in extra)):
        raise ValueError("Provide up to three extra far branch layer lists")
    if extra:
        if open_end or mode!="auto" or levels or audit or foils:
            raise ValueError("Branch terminals require auto sheet feeds on a through window")
        if not spec.get("far_layers"):
            raise ValueError("Expected far terminal layers")
        if len({spec["far_layers"][0],*(row[0] for row in extra)})!=1+len(extra):
            raise ValueError("Branch terminals must occupy distinct layers")
        ends.extend([(x1,"far")]*len(extra))
    for index,(x,end) in enumerate(ends):
        if end in spec.get("launch_ports",{}):
            from .launch import terminal
            group=set()
            entries=spec["launch_ports"][end]
            if not isinstance(entries,list) or len(entries)!=n or not all(isinstance(e,dict) for e in entries):
                raise ValueError("List launch pins in signal net order.")
            for net,entry in zip(netlist,entries):
                drive,sig,gnd,meta=terminal(board,spec,entry,net,mesh,basis,free,pec,depths,labels)
                columns.append(drive)
                signals.append(sig)
                group.add(gnd)
                info.append(dict(meta,end=end))
            if len(group)!=1:
                raise ValueError("Launch references must share a continuous return.")
            returns.append(group)
            continue
        layers=spec[end+"_layers"] if index<2 else extra[index-2]
        if len(layers) not in (2,3) or len(set(layers))!=len(layers):
            raise ValueError("Supply signal and one or two adjacent reference layers.")
        signal,*grounds=layers
        a=depths[signal]
        edge=sh.LineString([(x,y0),(x,y1)])
        sections=[metal.get((net,signal),sh.Polygon()).intersection(edge) for net in netlist]
        if any(s.geom_type!="LineString" or not s.length for s in sections):
            raise ValueError(f"{end} port needs one connected strip per signal.")
        adjacent=[l for l,z in depths.items() if z!=a and
                  not any(min(a,z)<v<max(a,z) for other,v in depths.items()
                          if other not in spec.get("_empty_layers",()))]
        if not set(grounds)<=set(adjacent):
            raise ValueError("Port needs an adjacent reference layer")
        if mode!="single":
            for layer in adjacent:
                plane=metal.get((ref,layer))
                if layer not in grounds and plane is not None and all(plane.covers(s) for s in sections):
                    grounds.append(layer)
        if (mode=="single" and len(grounds)!=1) or (mode=="split" and len(grounds)!=2):
            raise ValueError("Single needs one return and split needs two returns.")
        actual=("quasi_tem" if len(grounds)==2 else "single") if mode=="auto" else mode
        if extra:
            # Avoid assigning the other branches to ground in a static face solve.
            actual="split" if len(grounds)==2 else "single"
        if (levels or audit) and actual not in ("quasi_tem","wave"):
            raise ValueError("port_refinements requires quasi_tem or wave profiles at both ends.")
        side=np.all(abs(faces[:,:,0]-x)<2e-6,axis=1)
        electrodes=[]
        end_returns=set()
        for net,section in zip(netlist,sections):
            lo,hi=section.bounds[1::2]
            feeds=[]
            count=0
            sig_nodes=[]
            for ground in grounds:
                b=depths[ground]
                start=a+foils.get(signal,0.) if b>a else a
                if b<a:
                    b+=foils.get(ground,0.)
                if not metal.get((ref,ground),sh.Polygon()).covers(section):
                    raise ValueError(f"No continuous reference under {end} port on {net}")
                select=side&(center[:,1]>lo)&(center[:,1]<hi)&(center[:,2]>min(start,b))&(center[:,2]<max(start,b))
                ids=np.flatnonzero(select)
                if not len(ids) or pec[ids].any():
                    raise ValueError("Invalid port surface.")
                a1,b1,c1=faces[ids].transpose(1,0,2)
                area=np.linalg.norm(np.cross(b1-a1,c1-a1),axis=1).sum()/2
                if not np.isclose(area,section.length*abs(start-b),rtol=1e-5):
                    raise ValueError("Port area mismatch")
                vertices=np.unique(mesh.facets[:,ids])
                for h in (start,b):
                    nodes=vertices[np.abs(mesh.p[2,vertices]*1e3-h)<1e-8]
                    groups=np.unique(labels[nodes])
                    if len(groups)!=1 or not np.isin(nodes,mesh.facets[:,pec]).all():
                        raise ValueError("Port electrodes do not touch a continuous metal surface.")
                    if h==start:
                        sig_nodes.extend(nodes)
                    else:
                        end_returns.add(int(groups[0]))
                count+=len(ids)
                if actual not in ("quasi_tem","wave"):
                    feed=asm(vertical,FacetBasis(mesh,basis.elem,facets=ids))[free]
                    feeds.append(np.sign(b-a)*feed/(section.length*1e-3))
            if len(np.unique(labels[sig_nodes]))!=1:
                raise ValueError("Disconnected signal faces.")
            if foils:
                nodes=np.unique(mesh.facets[:,side])
                sig_nodes=nodes[labels[nodes]==labels[sig_nodes[0]]]
            electrodes.append(np.unique(sig_nodes))
            signals.append(int(labels[sig_nodes[0]]))
            if feeds:
                weights=[1/abs(depths[l]-a) for l in grounds]
                columns.append(np.average(feeds,axis=0,weights=weights))
            info.append(dict(end=end,net=net,signal=signal,reference=grounds[0],references=grounds,
                             port_mode=actual,width_mm=section.length,position_mm=[x,(lo+hi)/2,a],facets=count))
        if len(end_returns)>len(grounds):
            raise ValueError("Disconnected returns across port electrodes.")
        returns.append(end_returns)
        if actual in ("quasi_tem","wave"):
            chosen=levels
            if auto_levels:
                # Probe each end separately. Do not register a trial wave mode.
                _,_,probe=project(mesh,basis,free,np.flatnonzero(side&~pec),tags,media,electrodes,3,None,local)
                decision=_audit_port(probe["levels"],2,.02)
                if not decision["within_tolerance"]:
                    chosen=3
                info[-n]["port_audit"]=dict(decision,applied_level=chosen,automatic=True)
            profile,cap,calibration=project(mesh,basis,free,np.flatnonzero(side&~pec),tags,media,electrodes,chosen,wave if actual=="wave" else None,local)
            if calibration:
                info[-n]["port_refinement"]=calibration
            if audit:
                # Discard the trial profile. Only the selected level contributes
                # to the Maxwell operator, wave modes, sources and observations.
                _,_,trial=project(mesh,basis,free,np.flatnonzero(side&~pec),tags,media,
                                  electrodes,audit["levels"],None,local)
                info[-n]["port_audit"]=_audit_port(trial["levels"],levels,tolerance)
            columns.extend(profile.T)
            for row,values in zip(info[-n:],cap):
                row["port_capacitance_F_per_m"]=values.tolist()
    if (any(r!=returns[0] for r in returns[1:]) or
            len(set(signals))!=(2 if spec.get("dc_isolated_ports") else n) or
            (not spec.get("dc_isolated_ports") and
             any(signals[i:i+n]!=signals[:n] for i in range(n,len(signals),n))) or
            returns[0].intersection(signals)):
        raise ValueError("Disconnected or shorted signal and return paths within the cutout.")
    return np.column_stack(columns),info,wave


def _surfaces(spec,board,metal,groups,mesh,f):
    """Quadrature for exposed foil or sheet surfaces, including bore walls."""
    rho=_positive(spec.get("rho_ohm_m",1.724e-8),"rho_ohm_m")
    depth=np.sqrt(rho/(np.pi*f[0]*4e-7*np.pi))
    thickness=[_positive(board.thickness.get(layer),layer+" thickness") for _,layer in metal]
    if groups["barrel"]:
        thickness.append(_positive(spec.get("plating_mm"),"plating_mm"))
    if min(thickness)*1e-3 < 3*depth:
        raise ValueError("Foil and plating must be at least three skin depths at the lowest frequency.")
    surfaces={}
    overrides=spec.get("face_roughness",{})
    if "foil_cells" in groups:
        from .foil_loss import foil_surfaces
        return foil_surfaces(spec,groups,mesh,f,rho)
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


def solve(spec,out=None,*,bank=False,bus=False,open_end=False):
    kwargs=dict(out=out,bank=bank,bus=bus,open_end=open_end)
    if "adaptive_mesh" in spec:
        from .mesh_adapt import study
        return study(_solve_once,_bisect,spec,spec["adaptive_mesh"],**kwargs)
    return _solve_once(spec,**kwargs)


def _solve_once(spec,out,*,bank,bus,open_end,refinement=None):
    if "launch_ports" in spec:
        launches=spec["launch_ports"]
        if (not isinstance(launches,dict) or not launches or set(launches)-{"near","far"}
                or open_end or "far_branch_layers" in spec or spec.get("port_mode")=="wave"
                or spec.get("element_order",1)!=1 or spec.get("finite_foil")
                or spec.get("volume_mesher","extruded")!="extruded" or spec.get("reduce_to_reference_planes")
                or spec.get("z_pml") or spec.get("dc_isolated_ports")):
            raise ValueError("Launch ports need near/far pins on a full extruded first-order sheet mesh with static feeds.")
    count=len(spec["nets"])
    isolated=spec.get("dc_isolated_ports",False)
    if type(isolated)!=bool or isolated and (not bus or count!=1 or "far_branch_layers" in spec):
        raise ValueError("DC-isolated ports require a single unbranched bus trace.")
    if "far_branch_layers" in spec and (not bus or spec.get("conductor","pec")!="pec"):
        raise ValueError("Extra far branches require the PEC bus API")
    if open_end:
        if count!=1 or bank or bus or spec.get("port_mode")=="wave" or spec.get("conductor","pec")!="pec":
            raise ValueError("Open-end extraction requires one PEC trace with a static feed.")
    elif (count%2 and not bus) or not (1 if bus else 2)<=count<=(32 if bank or bus else 2):
        raise ValueError("Use one pair in cutout or 1 to 16 pairs in a channel cutout section.")
    lossy=spec.get("conductor","pec")=="perturbation"
    if not lossy and (spec.get("conductor","pec")!="pec" or any(k in spec for k in
            ("trace_roughness","plane_roughness","barrel_roughness","rho_ohm_m","plating_mm","face_roughness"))):
        raise ValueError("Default PEC omits metal loss. Choose conductor = perturbation to specify copper.")
    if "include_mask" in spec:
        raise ValueError("Routed solder mask is unsupported.")
    f=_frequencies(spec)
    adaptive=spec.get("adaptive_sweep")
    maximum=4096 if adaptive is not None else 101
    if not 2<=len(f)<=maximum or f[0]<=0:
        raise ValueError(f"Use 2..{maximum} positive frequencies.")
    walls=spec.get("sidewalls","pmc")
    if walls not in ("pmc","radiation"):
        raise ValueError("Choose pmc or radiation sidewalls.")
    workers=spec.get("frequency_workers",1)
    if isinstance(adaptive,dict) and "workers" in adaptive:
        if "frequency_workers" in spec and workers!=adaptive["workers"]:
            raise ValueError("Conflicting frequency_workers and adaptive_sweep.workers.")
        workers=adaptive["workers"]
    large=spec.get("large_mesh",False)
    if type(large)!=bool or large and spec.get("volume_mesher","extruded")!="extruded":
        raise ValueError("large_mesh is a boolean for extruded solves.")
    if type(workers)!=int or not 1<=workers<=8:
        raise ValueError("Use 1..8 frequency_workers.")
    z0=_positive(spec.get("z0_ohm",50),"z0_ohm")
    spec=dict(spec)
    spec.pop("_foil",None)
    finite=spec.get("finite_foil",False)
    if type(finite)!=bool or ("foil_fill" in spec and not finite):
        raise ValueError("Use finite_foil=true with foil_fill.")
    if finite and not isinstance(spec.get("foil_fill",{}),dict):
        raise ValueError("foil_fill must map copper layer names to dielectric properties.")
    board,metal,holes,xy,tri=_geometry(spec)
    if refinement is not None:
        xy,tri=refinement.setdefault("base",(xy,tri))
        refinement["score"]=np.zeros(len(tri))
    from .shield import reduce
    board,metal,holes,shield_info=reduce(board,metal,holes,spec)
    spec["_empty_layers"]=[layer for layer in board.layers if not holes and
                           not any(l==layer for _,l in metal)]
    if finite:
        if any(v.backdrill for v,_ in holes):
            raise ValueError("Use sheet mode for backdrills.")
        spec["_foil"]={layer:_positive(board.thickness.get(layer),"foil thickness") for layer in board.layers}
    mesh,xyz,cells,depths,media,tags=_volume(board,spec,xy,tri,metal,holes,
        extra_z=refinement.get("extra_z",()) if refinement else ())
    if refinement is not None:
        refinement["slabs"]=np.zeros(len(cells)//(3*len(tri)))
    from .edge2 import select
    mesh,element=select(mesh,spec)
    if spec.get("element_order")==2:
        if refinement is not None or spec.get("port_mode") not in ("single","split") or lossy:
            raise ValueError("Second-order cutouts require single or split feeds, PEC and fixed meshes.")
        cells=mesh.t.T
    if board.npth_window:
        centers=xyz[cells].mean(axis=1)
        for bore in board.npth_window:
            inside=sh.contains_xy(bore,*centers[:,:2].T)
            if not inside.any():
                raise ValueError("Unresolved nonplated hole.")
            tags[inside]=0
    via_models=_via_materials(spec,board,holes,media)
    pec,coverage,barrels,center,faces,groups=_boundaries(spec['reference_net'],mesh,xyz,cells,depths,tags,metal,holes,spec.get("_foil",{}),spec.get("open_return_barrels",[]),via_models)
    if via_models:
        mesh,tapers=_taper(spec,holes,depths,xyz,cells,mesh)
        faces=xyz[mesh.facets.T]
        center=faces.mean(axis=1)
    quality,quality_stats=_quality(xyz,cells,tags)
    absorber=None
    if "z_pml" in spec:
        from .pml import correction,settings
        if (spec.get("volume_mesher","extruded")!="extruded" or walls!="pmc" or refinement is not None
                or spec.get("port_mode") not in ("single","split") or lossy):
            raise ValueError("z_pml requires fixed extruded PEC meshes, single or split feeds and PMC lateral walls.")
        depth,strength,_=settings(spec["z_pml"])
        lower,upper=mesh.p[2].min(),mesh.p[2].max()
        ends=mesh.facets_satisfying(lambda x:np.isclose(x[2],lower,atol=1e-13,rtol=0)|
                                    np.isclose(x[2],upper,atol=1e-13,rtol=0),boundaries_only=True)
        pec[ends]=True
        lo,hi=lower+depth*.001,upper-depth*.001
        centers=mesh.p[2,mesh.t].mean(axis=0)
        region=np.flatnonzero((centers<lo)|(centers>hi))
        absorber=correction(Basis(mesh,element,elements=region,intorder=5),lo,hi,depth*.001,strength)
    basis=Basis(mesh,element)
    free=basis.complement_dofs(basis.get_dofs(facets=np.flatnonzero(pec)))
    edge_limit=65000 if spec.get("large_mesh") else (36000 if bank else 17000)
    budget=spec.get("max_free_edges",edge_limit)
    if large:
        edge_limit=340000
    if type(budget)!=int or not 1<=budget<=edge_limit:
        raise ValueError(f"max_free_edges must be an integer from 1 through {edge_limit}.")
    if len(free)>budget:
        raise MeshLimitError(f"Mesh has {len(free)} edges. Reduce mesh size below {budget} unconstrained edges for local direct solve.")
    if open_end:
        x0,y0,x1,y1=spec["bounds_mm"]
        walls_xy=sh.LineString([(x0,y0),(x1,y0),(x1,y1),(x0,y1)])
        if any(p.intersects(walls_xy) for (net,_),p in metal.items() if net==spec["nets"][0]):
            raise ValueError("Keep the open trace inside the window except at the near feed.")
    for end,x in zip(("near",) if open_end else ("near","far"),spec["bounds_mm"][::2]):
        if end in spec.get("launch_ports",{}):
            continue
        if end+"_layers" not in spec:
            spec[end+"_layers"]=_infer_layers(spec,metal,board.layers,x)
    G,ports,wave=_feeds(spec,mesh,basis,metal,depths,pec,center,faces,free,tags,media,open_end=open_end,board=board)
    K=asm(stiffness,basis)[free][:,free]
    terms=[]
    for i,mat in enumerate(media):
        ids=np.flatnonzero(tags==i)
        eps=mat["er"]*_relative_eps(mat,mat["er"],mat["tan_delta"],f)
        terms.append((asm(mass,basis.with_elements(ids))[free][:,free],eps))
    if absorber is not None:
        dk,dm=absorber
        K=K+dk[free][:,free]
        terms[0]=(terms[0][0]+dm[free][:,free],terms[0][1])
    from .portfield import radiation
    sides=radiation(mesh,basis,free,tags,pec) if walls=="radiation" else []
    # The terminal auxiliary variables avoid dense low-rank outer products
    # for distributed ports. Eliminating them restores drive*G@G.T exactly.
    coupling=csc_matrix(G)
    nports=G.shape[1]
    rhs=np.zeros((len(free)+nports,nports),complex)
    rhs[-nports:]=2*np.eye(nports)
    controls_by_idx={}
    losses_by_idx={}
    if lossy:
        surfaces,smooth=_surfaces(spec,board,metal,groups,mesh,f)
    backend=spec.get("factorization","auto")
    if backend not in ("auto","pivoted","recycled","projected","partitioned","pardiso"):
        raise ValueError("Use auto, recycled, projected, partitioned, pardiso or pivoted factorization.")
    if backend=="pardiso" and (workers!=1 or spec.get("backend","cpu")!="cpu"):
        raise ValueError("PARDISO uses internal CPU threads. Choose one frequency worker.")
    partitions={}
    if backend=="partitioned" and spec.get("backend","cpu")!="cpu":
        raise ValueError("Partitioned factorization requires CPU.")
    recycle=None
    if backend in ("recycled","projected"):
        if workers>1:
            raise ValueError("Recycled sweeps require one worker.")
        from .recycle import Snapshots
        recycle=Snapshots(nports)
    device=spec.get("backend","cpu")
    if device not in ("cpu","auto","cuda"):
        raise ValueError("Use cpu, auto or cuda for cutout backend.")
    gpu=None
    gpu_indices=[]
    gpu_error=[]
    if device!="cpu":
        if workers!=1 or backend=="pivoted":
            raise ValueError("CUDA and auto require one worker and auto or recycled factorization.")
        from .gpu import Direct
        gpu=Direct()
    fallbacks=[]
    nnz={}
    residual={}
    modal={}
    def evaluate(i):
        freq=f[i]
        k=2*np.pi*freq/299792458.
        drive=2j*np.pi*freq*4e-7*np.pi/z0
        base=K-k*k*sum(m*eps[i] for m,eps in terms)
        for region,B in sides:
            base=base+1j*k*np.sqrt(terms[region][1][i])*B
        profiles,block=G,coupling
        if wave:
            from .eigenport import solve as modes
            profiles=np.zeros_like(G)
            modal[i]=dict(frequency_hz=float(freq))
            for end,data,start in zip(("near","far"),wave,(0,nports//2)):
                rows,values,modal[i][end]=modes(data,k,[e[i].real for _,e in terms])
                profiles[rows,start:start+nports//2]=values
            block=csc_matrix(profiles)
        A=bmat([[base,block],[block.T,-eye(nports)/drive]],format="csc")
        # Try to preserve the symbolic ordering of this complex symmetric
        # system. Require a residual check for *each* driven terminal. Near
        # zero pivots and cavity poles can force standard partial pivoting.
        scales=np.linalg.norm(2*drive*profiles,axis=0)
        affine=None
        if backend=="projected":
            affine=[(1,K),*((-k*k*eps[i],m) for m,eps in terms)]
            affine.extend((1j*k*np.sqrt(terms[region][1][i]),B) for region,B in sides)
        trial=recycle.trial(base,profiles,drive,rhs,affine) if recycle else None
        options_list=[False] if backend=="pivoted" else [True,False]
        if gpu and not gpu_error:
            options_list.insert(0,"cuda")
        if trial is not None:
            options_list.insert(0,None)
        for symmetric in options_list:
            if symmetric=="cuda":
                try:
                    solution,nnz[i]=gpu.solve(A,rhs)
                    delta=A@solution-rhs
                    fields=solution[:-nports]
                    sample=profiles.T@fields-np.eye(nports)
                    residual[i]=float(np.maximum(np.linalg.norm(delta[:-nports],axis=0)/scales,
                                                 np.linalg.norm(delta[-nports:],axis=0)/2).max())
                    if not (residual[i]<1e-8 and np.max(abs(sample-sample.T))<1e-8
                            and np.linalg.norm(sample,ord=2)<=1.000001):
                        raise ValueError(f"CUDA check failed. Relative residual {residual[i]:.4g}, "
                                         f"reciprocity {np.max(abs(sample-sample.T)):.4g}, "
                                         f"maximum singular value {np.linalg.norm(sample,ord=2):.9g}.")
                except Exception as exc:
                    if device=="cuda":
                        raise ValueError(f"CUDA solve failed at {freq:g} Hz. {exc}") from exc
                    gpu_error.append(f"CUDA fallback to CPU from {freq:g} Hz. {exc}")
                    gpu.close()
                    continue
                gpu_indices.append(i)
                break
            options=dict(diag_pivot_thresh=0.,options={"SymmetricMode":True}) if symmetric else {}
            try:
                if symmetric is None:
                    solution=trial
                elif backend=="pardiso":
                    from .pardiso import solve as direct
                    solution,nnz[i]=direct(A,rhs)
                elif backend=="partitioned" and symmetric:
                    from .partition import solve as condense
                    solution,nnz[i],partitions[i]=condense(A,rhs,basis.doflocs[0,free])
                else:
                    factor=splu(A,permc_spec="MMD_AT_PLUS_A",**options)
                    nnz[i]=factor.nnz
                    solution=factor.solve(rhs)
                    del factor
            except (RuntimeError,np.linalg.LinAlgError) as exc:
                if not symmetric or backend=="pardiso":
                    raise ValueError("Sparse factorization failed. Check the mesh and frequency.") from exc
                fallbacks.append(i)
                continue
            delta=A@solution-rhs
            fields=solution[:-nports]
            sample=profiles.T@fields-np.eye(nports)
            residual[i]=float(np.maximum(np.linalg.norm(delta[:-nports],axis=0)/scales,
                                         np.linalg.norm(delta[-nports:],axis=0)/2).max())
            if backend=="pardiso" and not (residual[i]<1e-8 and np.max(abs(sample-sample.T))<1e-8
                    and np.linalg.norm(sample,ord=2)<=1.000001):
                raise ValueError("PARDISO failed the residual, reciprocity or passivity check.")
            if symmetric is False or (residual[i]<1e-8 and np.max(abs(sample-sample.T))<1e-8
                                 and np.linalg.norm(sample,ord=2)<=1.000001):
                break
            if symmetric:
                fallbacks.append(i)
        if not np.isfinite(residual[i]) or residual[i]>1e-6:
            raise ValueError(f"Large residual at {freq:g} Hz. Check low-frequency conditioning and mesh.")
        if recycle:
            if symmetric is None:
                recycle.accepted.append(i)
            else:
                recycle.add(i,fields)
        if lossy:
            change,baseline,fraction=_perturb(basis,free,fields,surfaces,smooth,i,freq,z0)
            controls_by_idx[i]=sample+baseline
            losses_by_idx[i]=fraction
            sample+=change
        if refinement is not None:
            from .mesh_adapt import indicators
            eps=np.array([e[i] for _,e in terms])
            refinement["score"]+=indicators(mesh,basis,free,fields,pec,tags,eps,k,len(tri),refinement["slabs"])
        if i==0 and out is not None:
            import meshio
            vector=np.zeros(basis.N,complex)
            vector[free]=fields[:,0] if count==1 else (fields[:,0]-fields[:,1])/np.sqrt(2)
            electric=basis.interpolate(vector).mean(axis=-1).T
            meshio.write_points_cells(Path(out)/"field.vtu",xyz,[("tetra",cells)],
                cell_data={"material_id":[tags],"mean_ratio":[quality],"E_real_V_m":[electric.real],"E_imag_V_m":[electric.imag]})
        return sample
    try:
        sweep_info=None
        if adaptive is not None:
            from .adaptive import sweep
            if lossy:
                def paired(i):
                    corrected=evaluate(i)
                    return corrected,controls_by_idx[i]
                both,sweep_info=sweep(f,paired,adaptive,workers=workers,paired=True)
                samples,controls=both[:,0],both[:,1]
            else:
                samples,sweep_info=sweep(f,evaluate,adaptive,workers=workers)
        elif recycle and len(f)>6:
            # Seed the space across the band before attempting intermediate points.
            seeds=np.unique(np.rint((len(f)-1)*np.array([0,1,.5,.15,.85])).astype(int))
            order=[*map(int,seeds),*sorted(set(range(len(f)))-set(seeds))]
            samples=[None]*len(f)
            for i in order:
                samples[i]=evaluate(i)
        elif workers>1:
            from concurrent.futures import ThreadPoolExecutor
            with ThreadPoolExecutor(max_workers=workers) as pool:
                samples=list(pool.map(evaluate,range(len(f))))
        else:
            samples=[evaluate(i) for i in range(len(f))]
    finally:
        if gpu:
            gpu.close()
    delays=spec.get("remove_delay_ps",[0]*G.shape[1])
    samples=np.asarray(samples)
    if "plane_coupling" in spec:
        from .plane_coupling import impedance,connect
        series,cavity_info=impedance(spec["plane_coupling"],f,nports)
        samples=connect(samples,series,z0)
    s=shift_reference(samples,f,delays)
    result=dict(frequency_hz=f.tolist(),s_real=s.real.tolist(),s_imag=s.imag.tolist(),z0_ohm=z0,
                field_frequency_hz=float(f[0]),window_mm=spec["bounds_mm"],dielectrics=media,
                mesh=dict(element_order=spec.get('element_order',1),mean_ratio=quality_stats,z_planes_mm=np.unique(xyz[:,2]).tolist() if spec.get("volume_mesher","extruded")=="extruded" else None,via_refine=spec.get("via_refine"),anchor_grid=spec.get("anchor_grid",False),
                          large_mesh=large,volume_mesher=spec.get("volume_mesher","extruded"),peak_factor_nnz=max(nnz.values()),tetrahedra=len(cells),free_edges=len(free),copper_facets=coverage,barrel_facets=barrels,
                          material_ids={i:m["name"] for i,m in enumerate(media)}),
                shield=shield_info,ports=ports,removed_delay_ps=delays,max_relative_residual=max(residual.values()),
                frequency_workers=workers,sidewalls=walls,adaptive_sweep=sweep_info,
                acceleration=dict(requested=device,cuda_indices=sorted(gpu_indices),
                                  cpu_indices=sorted(set(nnz)-set(gpu_indices)),
                                  symbolic_plans=gpu.plans if gpu else 0,
                                  estimated_peak_device_bytes=gpu.peak_bytes if gpu else 0,
                                  fallback=gpu_error),
                factorization=backend,pivot_fallback_indices=sorted(fallbacks),
                via_geometry=[dict(name=v.name,net=v.net,center_mm=list(v.center),land_layers=v.land_layers,backdrill=v.backdrill,
                                   layers=v.layers,drill_mm=v.drill,pad_diameters_mm=v.pad_diameters_mm,
                                   model=spec.get("via_models",{}).get(v.name,{"fill":"air"}),
                                   tip_depth_mm=_tip(v,depths) if v.backdrill else None,
                                   backdrills=v.backdrills,tip_depths_mm=[_tip(v,depths,d) for d in v.backdrills]) for v,_ in holes],
                warnings=["Experimental cutout with PEC sheets and drill-wall barrels. Foil thickness, plating loss, mask and roughness are omitted.",
                          "Port truncation and sidewall choice affect reflection. Sweep window and mesh before relying on results.",
                          "Matched delay removal shifts phase only. It does not correct port mismatch."])

    if "plane_coupling" in spec:
        result["plane_coupling"]=cavity_info
        result["warnings"].append("External series plane model. Fields and loss fractions refer to the local solve. Exclude overlapping return impedance.")
    if backend=="partitioned":
        result["partition_interface_size"]=partitions
    if board.npth_window:
        result["unplated_holes"]=len(board.npth_window)
    if via_models:
        result["taper_diameters_mm"]=tapers
        result["warnings"].append("Via caps use zero-thickness PEC. Solid copper fills exclude internal fields. Check fill properties against fabrication data.")
    if "launch_ports" in spec:
        result["warnings"].append("Lumped launch impedance depends on the exterior integration path. Check air spacing and return selection.")
    if spec.get("open_return_barrels"):
        result["open_return_barrels"]=spec["open_return_barrels"]
        result["warnings"].append("Fault study with unplated reference bores and retained lands.")
    result["warnings"].extend(gpu_error)
    if spec.get("volume_mesher")=="gmsh":
        result["warnings"].append("Unstructured mesh. Refine along the full signal path and at transitions. Refining only the port regions can worsen reflection. Check a straight control and compare complex S across meshes.")
    if recycle:
        result["recycling"]=dict(direct_indices=recycle.direct,reused_indices=recycle.accepted,
                                  final_basis_size=recycle.Q.shape[1],operator_projections=recycle.projections)
        result["warnings"].append("Reduced field solutions are checked against the full system. Verify near resonances with direct solves.")
    if finite:
        result["foil_thickness_mm"]=spec["_foil"]
        result["mesh"]["pec_volume_cells"]=int(np.count_nonzero(tags==-1))
        result["mesh"]["material_ids"][-1]="Solid PEC"
        result["warnings"][0]="Extruded rectangular PEC foil with dielectric-filled gaps. Metal loss and solder mask omitted."
    if any(len(p["references"])==1 and p["signal"] not in (board.layers[0],board.layers[-1]) for p in ports):
        result["warnings"].append("Internal signal driven against one reference only. Verify both enclosing returns.")
    if walls=="pmc":
        result["warnings"].append("Magnetic transverse walls can support artificial cavity resonances.")
    if walls=="radiation":
        result["warnings"].append("First-order local radiation on transverse walls is approximate at grazing incidence.")
    if wave:
        for end,row in zip(("near","far"),ports[::nports//2]):
            row["wave_modes"]=[dict(frequency_hz=modal[i]["frequency_hz"],**modal[i][end]) for i in sorted(modal)]
        result["warnings"].append("Vector wave profiles use real permittivity and magnetic lateral boundaries. Only the selected terminals are loaded.")
    if any(p["port_mode"]=="quasi_tem" for p in ports):
        result["warnings"].append("Static port profiles at nominal permittivity. No higher-order modal termination.")
    for port in ports:
        audit=port.get("port_audit")
        if audit and not audit["within_tolerance"]:
            result["warnings"].append(f'{port["end"]} port impedance audit exceeded tolerance. Compare calibrated and refined volume solutions.')
    if not spec.get("port_refinements") and any(p["port_mode"] in ("quasi_tem","wave")
            and len(p["references"])==2 for p in ports):
        result["warnings"].append("Unrefined stripline port faces can bias return loss. Try port_refinements='auto'.")
    if spec.get("port_refinements"):
        result["warnings"].append("Experimental reciprocal terminal scaling from transverse mesh refinement. Verify against volume refinement.")
    if absorber is not None:
        result["z_pml"]=spec["z_pml"]
        result["warnings"].append("Experimental PEC-backed z absorbers only. Lateral walls remain magnetic.")
    if isolated:
        result["warnings"].append("DC-isolated input and output. Transmission is by field coupling.")
    if sweep_info:
        result["warnings"].append("Interpolated samples can miss narrow resonances. Confirm critical frequencies directly.")
        if sweep_info["interpolation"] in ("aaa","rational"):
            result["warnings"].append("AAA passivity projection covers interpolated grid points only. Check direct samples and broadband causality.")
        if sweep_info["interpolation"] in ("phase","cubic"):
            result["warnings"].append("Polar interpolation does not guarantee passivity. Check the exported network.")
    if lossy:
        indices=sorted(losses_by_idx)
        if adaptive is None:
            controls=[controls_by_idx[i] for i in indices]
        # Fractions are real nonnegative power estimates. Interpolate them
        # linearly in frequency instead of applying a phase transform.
        curves={key:np.interp(f,f[indices],[losses_by_idx[i][key] for i in indices])
                for key in losses_by_idx[indices[0]]}
        losses=[{key:float(values[i]) for key,values in curves.items()} for i in range(len(f))]
        if "plane_coupling" in spec:
            controls=connect(np.asarray(controls),series,z0)
        control=shift_reference(np.asarray(controls),f,delays)
        result.update(conductor_model="First-order surface impedance",loss_fractions=losses,
                      smooth_real=control.real.tolist(),smooth_imag=control.imag.tolist(),
                      rho_ohm_m=spec.get("rho_ohm_m",1.724e-8),
                      roughness={k:spec.get("face_roughness",{}).get(k,spec.get(k.split("_")[0]+"_roughness",{"model":"smooth"})) for k in surfaces})
        if any(v.get("model") == "modified_hammerstad" for v in result["roughness"].values()):
            result["warnings"].append("Modified Hammerstad scales resistance and reactance equally. Use causal_hammerstad for broadband timing.")
        result["warnings"][0]=("First-order metal loss on extruded PEC foil faces and edge walls. No field redistribution or mask. Check mesh sensitivity."
                               if finite else "First-order metal loss from PEC fields on both sheet faces. No foil volume, edge walls, field redistribution or mask. Check mesh sensitivity.")
    return result
