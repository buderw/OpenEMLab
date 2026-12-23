"""Optional conformal tetrahedra from Gmsh OCC fragments in millimetres."""
from threading import Lock
import numpy as np
import shapely as sh

_lock = Lock()


def generate(spec, z, depths, metal, holes, limit, unplated=()):
    try:
        import gmsh
    except (ImportError, OSError) as exc:
        raise ValueError("Install gmsh==4.15.2 with its runtime libraries for volume_mesher=gmsh.") from exc
    with _lock:
        if gmsh.isInitialized():
            raise ValueError("Run cutout in a separate process from an active Gmsh session.")
        gmsh.initialize(readConfigFiles=False, interruptible=False)
        try:
            gmsh.option.setNumber("General.Terminal", 0)
            gmsh.option.setNumber("General.NumThreads", 1)
            gmsh.model.add("coupon")
            return _build(gmsh, spec, z, depths, metal, holes, limit, unplated)
        except ValueError:
            raise
        except Exception as exc:
            raise ValueError(f"Gmsh failed to mesh the cutout: {exc}") from exc
        finally:
            gmsh.finalize()


def _build(g, spec, z, depths, metal, holes, limit, unplated=()):
    occ = g.model.occ
    x0, y0, x1, y1 = spec["bounds_mm"]
    pitch = float(spec["mesh_mm"])
    if (x1-x0)*(y1-y0)*sum(max(1., h/pitch) for h in np.diff(z))/pitch**2 > limit:
        raise ValueError("Gmsh pitch exceeds the tetrahedron budget.")
    slabs = [(3, occ.addBox(x0, y0, low, x1-x0, y1-y0, high-low))
             for low, high in zip(z, z[1:])]
    tools = []

    def polygon(shape, height):
        def loop(ring):
            pts = [occ.addPoint(x, y, height) for x, y in ring.coords[:-1]]
            return occ.addCurveLoop([occ.addLine(a,b) for a,b in zip(pts, pts[1:]+pts[:1])])
        p = sh.orient_polygons(shape)
        return occ.addPlaneSurface([loop(p.exterior), *map(loop, p.interiors)])

    def prism(shape, low, high):
        face = polygon(shape, low)
        tools.extend(e for e in occ.extrude([(2, face)], 0, 0, high-low) if e[0]==3)

    for (net, layer), shape in metal.items():
        for p in sh.get_parts(shape):
            if p.area:
                tools.append((2, polygon(p, depths[layer])))
        if net in spec["nets"]:
            for x in (x0, x1):
                cross = shape.intersection(sh.LineString([(x,y0),(x,y1)]))
                if cross.length:
                    for y in cross.bounds[1::2]:
                        a, b = (occ.addPoint(x, y, h) for h in (z[0],z[-1]))
                        tools.append((1, occ.addLine(a,b)))
    for bore in unplated:
        prism(bore,z[0],z[-1])
    from .cutout import _tip
    for via, bore in holes:
        # Only the two bore cross sections share the stop plane. No
        # box-wide split is needed for a stub ending inside a dielectric.
        lo,hi=depths[via.layers[0]],depths[via.layers[-1]]
        for drill,shape in zip(via.backdrills,via.backdrill_bores):
            entry=depths[drill["from_layer"]]
            tip=_tip(via,depths,drill)
            prism(shape,min(entry,tip),max(entry,tip))
            if entry==lo:
                lo=tip
            else:
                hi=tip
        prism(bore,lo,hi)
    occ.fragment(slabs, tools)
    occ.synchronize()
    mesh = g.model.mesh
    for key, val in {"MeshSizeMax":pitch, "MeshSizeFromPoints":0,
                     "MeshSizeExtendFromBoundary":0, "MeshSizeFromCurvature":0,
                     "ElementOrder":1, "Algorithm3D":1}.items():
        g.option.setNumber("Mesh."+key, val)
    boxes = []
    for region in spec.get("refine", []):
        a, b, c, d = region["bounds_mm"]
        lo, hi = region.get("z_mm", [z[0], z[-1]])
        if not z[0] <= lo < hi <= z[-1]:
            raise ValueError("Refinement z_mm must be inside the domain.")
        step = float(region["pitch_mm"])
        if (c-a)*(d-b)*max(hi-lo,step)/step**3 > limit:
            raise ValueError("Refinement exceeds tetrahedron budget.")
        field = mesh.field.add("Box")
        for key, val in dict(XMin=a, XMax=c, YMin=b, YMax=d, ZMin=lo, ZMax=hi,
                             VIn=step, VOut=pitch).items():
            mesh.field.setNumber(field,key,val)
        boxes.append(field)
    if boxes:
        bg = mesh.field.add("Min")
        mesh.field.setNumbers(bg,"FieldsList",boxes)
        mesh.field.setAsBackgroundMesh(bg)
    mesh.generate(3)
    ids, coords, _ = mesh.getNodes()
    kinds, _, blocks = mesh.getElements(3)
    if list(kinds)!=[4]:
        raise ValueError("Gmsh must return linear tetrahedra.")
    labels, inverse = np.unique(blocks[0],return_inverse=True)
    order = ids.argsort()
    xyz = coords.reshape(-1,3)[order[np.searchsorted(ids[order],labels)]]
    cells = np.sort(inverse.reshape(-1,4),axis=1).astype(np.int32)
    if len(cells)>limit:
        raise ValueError(f"Gmsh generated {len(cells)} tetrahedra above the {limit} limit.")
    points = xyz[cells]
    volumes = abs(np.linalg.det(points[:,1:]-points[:,:1]))/6
    depth = points[:,:,2]
    layers = np.searchsorted(z, depth.mean(axis=1))-1
    if np.any(layers<0) or np.any(layers>=len(z)-1):
        raise ValueError("Gmsh generated cells outside the stack.")
    planes = np.array(z)
    if (np.any(depth.min(axis=1)<planes[layers]-1e-8) or
            np.any(depth.max(axis=1)>planes[layers+1]+1e-8) or np.any(volumes<=1e-16) or
            not np.allclose(np.bincount(layers,weights=volumes,minlength=len(z)-1),
                            (x1-x0)*(y1-y0)*np.diff(z),rtol=1e-7,atol=1e-12)):
        raise ValueError("Invalid tetrahedra or incomplete dielectric coverage.")
    return xyz, cells, layers
