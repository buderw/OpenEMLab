"""Volumetric copper DC conduction on conforming, extruded tetrahedral meshes."""
from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import shapely as sh
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

from .board import Board, GRID, RHO, _get, _pad_shape, _place, _positive
from .dc import _circuit, _integer, _reduce_contacts


def _contacts(board, names):
    pads = {}
    for name in sorted(names):
        if name in board.contacts:
            key, pad = board.contacts[name]
        else:
            # A through-hole terminal uses the footprint-side pad annulus.
            barrel = next((x for x in board.barrels if x.name == name), None)
            if barrel is None:
                raise ValueError(f"No copper electrode found for {name}")
            fp, record = board.pads[name][0]
            layer = str(_get(fp, "layer")[1])
            key = barrel.net, layer
            at = _get(record, "at")
            pad = _place(_pad_shape(record), barrel.center, float(at[3]) if len(at)>3 else 0.)
        if key[1] not in (board.layers[0], board.layers[-1]):
            raise ValueError(f"Electrode {name} must be on the top or bottom copper")
        shape = sh.intersection(pad, board.copper[key], grid_size=GRID)
        if not shape.area:
            raise ValueError(f"No pad surface remains at {name}")
        pads[name] = (key, shape)
    return pads


def _regions(board, spec):
    """Partition volumes at copper faces. Annular barrels fill dielectric gaps only."""
    pieces, layers = [], {}
    count = _integer(spec.get("thickness_cells", 1), "thickness_cells")
    previous = None
    for layer in board.layers:
        sections = [(net, shape) for (net, k), shape in board.copper.items() if k == layer]
        if not sections:
            continue
        t = _positive(board.thickness.get(layer), f"{layer} thickness")
        z = board.z.get(layer)
        if z is None and len({k for _, k in board.copper}) == 1:
            z = 0.
        if not isinstance(z, (float, int)) or not math.isfinite(z):
            raise ValueError("Need stackup or z_mm_by_layer for all selected layers")
        top, bottom = z - t/2, z + t/2
        if previous is not None and top <= previous:
            raise ValueError("Copper layers overlap or have no dielectric gap")
        previous = bottom
        components = [part for _, shape in sections for part in sh.get_parts(shape)]
        layers[layer] = {
            "z_mm": z, "thickness_mm": t, "nets": len(sections), "conductors": len(components),
            "holes": sum(len(part.interiors) for part in components),
            "area_mm2": sum(shape.area for shape in components),
            "declared_drills": len(board.holes[layer]),
        }
        for net, shape in sections:
            pieces.append((dict(kind="layer", net=net, layer=layer, name=f"{layer} {net}",
                                z0_mm=top, z1_mm=bottom, cells=count), shape))
    gaps = {}
    for barrel in board.barrels:
        barrel.require_all_lands("Volume DC")
        p = _positive(spec.get("plating_mm"), "plating_mm")
        outer = sh.Point(barrel.center).buffer(barrel.drill/2 + p)
        ring = sh.difference(outer, barrel.bore, grid_size=GRID)
        if not ring.area:
            raise ValueError(f"Unresolved plating for {barrel.name}")
        for layer in barrel.layers:
            copper = board.copper[barrel.net, layer]
            if sh.difference(ring, copper, grid_size=GRID).area > 1e-5 * ring.area:
                raise ValueError(f"{barrel.name} plating does not fit copper landing on {layer}")
        for left, right in zip(barrel.layers, barrel.layers[1:]):
            if any(sh.intersects(other, ring) for other in gaps.get(left, [])):
                raise ValueError(f"Overlapping barrels at {barrel.name}")
            gaps.setdefault(left, []).append(ring)
            z0 = layers[left]["z_mm"] + layers[left]["thickness_mm"]/2
            z1 = layers[right]["z_mm"] - layers[right]["thickness_mm"]/2
            name = barrel.name if len(barrel.layers)==2 else f"{barrel.name}@{left}-{right}"
            count = _integer(spec.get("barrel_cells", max(2, math.ceil((z1-z0)/.2))), "barrel_cells")
            pieces.append((dict(kind="barrel", net=barrel.net, name=name, layer=f"{left}-{right}",
                                z0_mm=z0, z1_mm=z1, cells=count, xy_mm=list(barrel.center),
                                drill_mm=barrel.drill, plating_mm=p,
                                analytic_area_mm2=math.pi*p*(barrel.drill+p)), ring))
    return pieces, layers


def _planar(pieces, pads, pitch, *, background=True):
    """Node all boundaries on one grid, then triangulate once for every layer."""
    shapes = [shape for _,shape in pieces] + [shape for _,shape in pads.values()]
    xmin, ymin, xmax, ymax = sh.total_bounds(shapes)
    nx, ny = math.ceil((xmax-xmin)/pitch), math.ceil((ymax-ymin)/pitch)
    if max(nx, 1)*max(ny, 1) > 250_000:
        raise ValueError("Increase mesh_mm or use a smaller XY cutout")
    # Half-cell offset reduces grid coincidences with rounded features.
    lines = [shape.boundary for shape in shapes]
    if background:
        lines.extend(sh.LineString([(x,ymin-pitch),(x,ymax+pitch)])
                 for x in xmin + pitch*(.5+np.arange(nx)) if x < xmax)
        lines.extend(sh.LineString([(xmin-pitch,y),(xmax+pitch,y)])
                 for y in ymin + pitch*(.5+np.arange(ny)) if y < ymax)
    noded = sh.union_all(lines, grid_size=GRID)
    faces = sh.get_parts(sh.polygonize(sh.get_parts(noded)))
    chosen = np.zeros(len(faces), dtype=bool)
    probes = sh.point_on_surface(faces)
    for _, shape in pieces:
        sh.prepare(shape)
        chosen |= sh.contains(shape, probes)
    triangulated = sh.get_parts(sh.constrained_delaunay_triangles(faces[chosen]))
    if not len(triangulated):
        raise ValueError("No resolved copper in footprint mesh")
    coords = sh.get_coordinates(triangulated).reshape(-1,4,2)[:, :3]
    xy, ids = np.unique(np.rint(coords.reshape(-1,2)/GRID).astype(np.int64), axis=0, return_inverse=True)
    tri = np.sort(ids.reshape(-1,3), axis=1)
    return xy * GRID, tri, sh.points(coords.mean(axis=1))


def _mesh(pieces, pads, pitch, mode, bottom_layer):
    xy, tri, probes = _planar(pieces, pads, pitch)
    boundaries, raw_tets, regions, labels = {}, [], [], []
    node_contacts = {}
    total = 0

    def plane(z):
        if z not in boundaries:
            boundaries[z] = len(boundaries)
        return len(xy)*boundaries[z]

    for index, (record, shape) in enumerate(pieces, 1):
        subset = sh.contains(shape, probes)
        base = tri[subset]
        n = record["cells"]
        total += len(base)*3*n
        if total > 400_000:
            raise ValueError("Mesh exceeds 400000 tetrahedra. Increase pitch or reduce subdivisions.")
        if not len(base):
            raise ValueError(f"Empty region {record['name']}")
        levels = np.linspace(record["z0_mm"], record["z1_mm"], n+1)
        offsets = [plane(z) for z in levels]
        # A globally sorted vertex order gives the same diagonal on shared prism walls.
        for a, b in zip(offsets, offsets[1:]):
            i,j,k = (base+a).T
            u,v,w = (base+b).T
            raw_tets.extend((np.column_stack((i,j,k,w)), np.column_stack((i,j,v,w)),
                             np.column_stack((i,u,v,w))))
        cells = len(base)*3*n
        labels.append(np.full(cells, index, dtype=np.int32))
        regions.append(dict(record, id=index, tetrahedra=cells, area_mm2=shape.area,
                            reference_volume_mm3=shape.area*(levels[-1]-levels[0])))
        if record["kind"] != "layer":
            continue
        for name, (key, pad) in pads.items():
            if key != (record["net"],record["layer"]):
                continue
            selection = subset & sh.contains(pad, probes)
            ids = np.unique(tri[selection])
            if not len(ids):
                raise ValueError(f"Mesh missed electrode {name}")
            use = offsets if mode == "through" else [offsets[-1 if key[1] == bottom_layer else 0]]
            node_contacts[name] = np.concatenate([ids+off for off in use])

    sparse, mapping = np.unique(np.concatenate(raw_tets).ravel(), return_inverse=True)
    if len(sparse) > 100_000:
        raise ValueError("Mesh exceeds 100000 nodes. Use a smaller cutout or increase mesh_mm.")
    z = np.array(list(boundaries))[sparse//len(xy)]
    xyz = np.column_stack((xy[sparse % len(xy)], z))
    contacts = {key: np.searchsorted(sparse, group) for key,group in node_contacts.items()}
    return xyz, mapping.reshape(-1,4), np.concatenate(labels), regions, contacts


def _basis(xyz, tets):
    """Orient each element positively. Return gradients in 1/m and volumes in m³."""
    edges = (xyz[tets[:, 1:]] - xyz[tets[:, :1]]) * .001
    determinant = np.linalg.det(edges)
    if np.any(determinant == 0):
        raise ValueError("Degenerate tetrahedron. Adjust mesh_mm.")
    negative = determinant < 0
    tets[negative, 1:3] = tets[negative, 2:0:-1]
    edges[negative, :2] = edges[negative, 1::-1]
    opposite = np.linalg.inv(edges).transpose(0,2,1)
    gradients = np.concatenate((-opposite.sum(axis=1, keepdims=True), opposite), axis=1)
    return gradients, np.abs(determinant)/6


def _surface(xyz, tets, pieces):
    """Count exposed faces and check their area against the joined copper solids."""
    faces = tets[:, [[0,1,2],[0,1,3],[0,2,3],[1,2,3]]].reshape(-1,3)
    faces.sort(axis=1)
    # Pack sorted triples in int64. Node count is capped at 100000.
    n = len(xyz)
    codes = (faces[:,0].astype(np.int64)*n + faces[:,1])*n + faces[:,2]
    _, first, counts = np.unique(codes, return_index=True, return_counts=True)
    if counts.max() > 2:
        raise ValueError("Nonmanifold copper mesh")
    exposed = faces[first[counts==1]]
    a,b,c = xyz[exposed].transpose(1,0,2)
    area = float(np.linalg.norm(np.cross(b-a,c-a),axis=1).sum()/2)
    # A barrel replaces two copper landing patches and hides its own end caps.
    reference = sum(shape.length*(item["z1_mm"]-item["z0_mm"]) +
                    (2 if item["kind"] == "layer" else -2)*shape.area for item,shape in pieces)
    error = abs(area/reference-1)
    if error > 1e-4:
        raise ValueError("Mesh surface coverage failed. Inspect layer joins or adjust mesh_mm.")
    return dict(exterior_faces=len(exposed), exterior_area_mm2=area,
                reference_exterior_area_mm2=reference, relative_surface_error=error)


def _matrix(dofs, ids, tets, gradients, volumes, rho, contact_ohm):
    n = int(dofs.max())+1
    contacts = {}
    for name, value in contact_ohm.items():
        if name not in ids:
            raise ValueError(f"Unknown terminal {name}")
        contacts[name] = (n, ids[name], _positive(value, "contact_ohm"))
        ids[name] = n
        n += 1
    # Assemble symmetric stiffness in chunks to limit peak working memory.
    mat = coo_matrix((n,n), dtype=float).tocsr()
    weights = volumes / rho
    for first in range(0, len(tets), 32_768):
        part = slice(first, first+32_768)
        g = gradients[part]
        k = np.einsum("tik,tjk,t->tij", g, g, weights[part])
        local = dofs[tets[part]]
        rows = np.repeat(local,4,axis=1).ravel()
        cols = np.tile(local,(1,4)).ravel()
        mat += coo_matrix((k.ravel(), (rows,cols)), shape=mat.shape).tocsr()
    if contacts:
        entries = []
        for a,b,r in contacts.values():
            entries.extend([(a,b,-1/r),(b,a,-1/r)])
        row,col,data = zip(*entries)
        mat += coo_matrix((data,(row,col)),shape=mat.shape).tocsr()
    mat.setdiag(0)
    mat.setdiag(-np.asarray(mat.sum(axis=1)).ravel())
    mat.eliminate_zeros()
    return mat, contacts


def _write(path, xyz, tets, tags, terminals, v, active, j, loss, heat, resistivity):
    import meshio

    electrode = np.zeros(len(xyz), dtype=np.int32)
    for index, group in enumerate(terminals.values(), 1):
        electrode[group] = index
    points = {"voltage_V":v, "active":active.astype(np.uint8), "terminal_id":electrode}
    cells = {"J_A_per_m2":[j], "loss_W":[loss], "region_id":[tags],
             "active":[active[tets[:,0]].astype(np.uint8)]}
    if heat is not None:
        points["steady_C"] = heat.temperature
        if heat.coupled:
            cells["rho_ohm_m"] = [resistivity]
    meshio.write_points_cells(path, xyz, [("tetra",tets)], point_data=points,cell_data=cells)


def solve(spec: dict, out: Path | None = None) -> dict:
    """Mesh selected KiCad conductors, solve DC, and optionally export solid.vtu."""
    mesh_only=spec.get("mesh_only",False)
    all_nets=spec.get("all_nets",mesh_only)
    if not isinstance(mesh_only,bool) or not isinstance(all_nets,bool):
        raise ValueError("mesh_only and all_nets must be booleans")
    if mesh_only and ("source" in spec or "loads" in spec):
        raise ValueError("Remove source and loads from a mesh-only study.")
    if mesh_only and "thermal" in spec:
        raise ValueError("Heat transfer requires an electrical solve.")
    thermal_only=spec.get("thermal_only",False)
    if not isinstance(thermal_only,bool):
        raise ValueError("thermal_only must be boolean.")
    if thermal_only:
        settings=spec.get("thermal",{})
        if mesh_only or {"source","loads","contact_ohm"} & set(spec) or "feedback" in settings:
            raise ValueError("Remove electrical and mesh-only settings for thermal_only.")
        if "laminate" not in settings or not (settings.get("sources") or settings.get("power_map")):
            raise ValueError("thermal_only needs a laminate and component sources.")
        names=set(settings.get("ambient_terminals",[]))
    else:
        names = set() if mesh_only else {entry[k] for entry in [spec["source"], *spec["loads"]] for k in ("positive","negative")}
    board = Board(spec)
    inventory=board.inventory()
    selected={board.pad_net(name) for name in names}
    laminate = "laminate" in spec.get("thermal",{})
    if {"sources","power_map","film_map","packages","heatsinks"} & set(spec.get("thermal",{})) and not laminate:
        raise ValueError("Component sources require a laminate domain.")
    if laminate and (inventory["unmodeled"] or spec.get("all_nets") is False):
        raise ValueError("Laminate heat transfer needs all named copper and no unmodeled features.")
    if all_nets or laminate:
        selected.update(inventory["named_nets"])
    if not selected:
        raise ValueError("No named copper selected. Enable all_nets for a mesh-only study.")
    inventory["meshed_nets"]=sorted(selected)
    inventory["excluded_nets"]=sorted(set(inventory["named_nets"])-selected)
    notes=[]
    if inventory["excluded_nets"]:
        notes.append("Only terminal nets meshed. See inventory.excluded_nets or set all_nets to true.")
    if inventory["unmodeled"]:
        notes.append("Unassigned features or copper graphics not meshed. Inspect inventory.unmodeled.")
    board.build(selected)
    pads = _contacts(board, names)
    rho = _positive(spec.get("rho_ohm_m", RHO), "rho_ohm_m")
    pitch = _positive(spec.get("mesh_mm", .5), "mesh_mm")
    mode = spec.get("contact_mode", "face")
    if mode not in ("face","through"):
        raise ValueError("contact_mode must be face or through")
    pieces, layers = _regions(board, spec)
    domain = None
    if laminate:
        from .laminate import build
        electrical,domain = build(board,pieces,pads,pitch,mode,spec)
        xyz,tets,tags,regions,terminals = electrical
    else:
        xyz, tets, tags, regions, terminals = _mesh(pieces, pads, pitch, mode, board.layers[-1])
    surface = _surface(xyz, tets, pieces)
    grad, volume = _basis(xyz, tets)
    measured = np.bincount(tags, volume)*1e9
    for item in regions:
        item["volume_mm3"] = float(measured[item["id"]])
        item["relative_volume_error"] = abs(item["volume_mm3"]/item["reference_volume_mm3"] - 1)
    coverage = max(item["relative_volume_error"] for item in regions)
    if coverage > 1e-4:
        raise ValueError("Mesh volume check failed. Adjust mesh_mm and inspect conductor boundaries.")
    if mesh_only:
        result=dict(model="Copper geometry only",mesh_only=True,inventory=inventory,warnings=notes,
                    board=dict(path=str(board.path),sha256=board.digest,mesh_mm=pitch),
                    mesh=dict(nodes=len(xyz),tetrahedra=len(tets),regions=regions,layers=layers,
                              volume_mm3=float(measured.sum()),max_relative_volume_error=coverage,**surface),
                    checks=dict(relative_surface=surface["relative_surface_error"],relative_volume=coverage))
        if out is not None:
            import meshio
            out=Path(out)
            out.mkdir(parents=True,exist_ok=True)
            meshio.write_points_cells(out/"solid.vtu",xyz,[("tetra",tets)],cell_data={"region_id":[tags]})
        return result
    if thermal_only:
        from .thermal import CopperHeat
        heat=CopperHeat(xyz,tets,terminals,rho,spec["thermal"],domain)
        heat.converged(None,np.zeros(len(tets)))
        result=dict(model="Prescribed component heat on a laminated board",thermal_only=True,
                    inventory=inventory,warnings=notes,board=dict(path=str(board.path),sha256=board.digest,mesh_mm=pitch),
                    mesh=dict(nodes=len(domain["xyz"]),tetrahedra=len(domain["tets"]),regions=domain["regions"]),
                    checks=dict(relative_volume=coverage,relative_surface=surface["relative_surface_error"]))
        if out is not None:
            Path(out).mkdir(parents=True,exist_ok=True)
        heat.report(result,out)
        return result
    dofs, electrode_ids = _reduce_contacts(terminals, len(xyz))
    heat = None
    if "thermal" in spec:
        from .thermal import CopperHeat
        heat = CopperHeat(xyz,tets,terminals,rho,spec["thermal"],domain)
    while True:
        # _matrix adds external resistor nodes. Always start at the original electrodes.
        ids = electrode_ids.copy()
        resistivity = rho if heat is None else heat.resistivity()
        mat, contacts = _matrix(dofs, ids, tets, grad, volume, resistivity, spec.get("contact_ohm",{}))
        v, active, warnings, loads, supply, injected, returned, kcl = _circuit(mat, ids, spec)
        potentials = v[dofs[tets]]
        j = -np.einsum("tik,ti->tk", grad, potentials - potentials[:, :1])/np.asarray(resistivity).reshape(-1,1)
        loss = resistivity*volume*np.einsum("tk,tk->t", j,j)
        if heat is None or heat.converged(v,loss):
            break
    total_loss = float(loss.sum())
    mesh = dict(nodes=len(xyz), tetrahedra=len(tets), active_dofs=int(active.sum()),
                conductor_components=connected_components(mat, directed=False, return_labels=False),
                regions=regions, layers=layers, terminal_ids={k:i for i,k in enumerate(terminals,1)},
                volume_mm3=float(measured.sum()), max_relative_volume_error=coverage, **surface)
    warnings.extend(notes)
    result = dict(mesh=mesh, inventory=inventory,board=dict(path=str(board.path), sha256=board.digest, mesh_mm=pitch),
                  model="3D linear tetrahedral copper conduction", contact_mode=mode, rho_ohm_m=rho,
                  terminals={key: float(v[i]) for key,i in ids.items()},
                  source=dict(voltage_V=supply, current_A=injected, return_A=returned, power_W=supply*injected),
                  loads={}, vias={}, contacts={}, warnings=warnings, copper_loss_W=total_loss,
                  peak_element_A_per_m2=float(np.linalg.norm(j,axis=1).max()))
    for item in regions:
        mask = tags == item["id"]
        item["loss_W"] = float(loss[mask].sum())
        if item["kind"] == "barrel":
            length = (item["z1_mm"]-item["z0_mm"])*.001
            # Axial average of integrated cross-section flux in the dielectric gap.
            current = float(np.sum(j[mask,2]*volume[mask])/length)
            result["vias"][item["name"]] = dict(current_A=current if active[dofs[tets[mask][0,0]]] else None,
                                                loss_W=item["loss_W"], depth_mm=length*1000)
    for key,(a,b,r) in contacts.items():
        current = float(v[a]-v[b])/r
        power = r * current**2
        total_loss += power
        result["contacts"][key] = dict(current_A=current, loss_W=power, resistance_ohm=r)
    delivered = 0.
    for name,(p,m,current) in loads.items():
        seen = float(v[p]-v[m])
        delivered += current*seen
        if seen <= 0:
            warnings.append(f"Nonpositive voltage at {name} under fixed-current loading")
        result["loads"][name] = dict(current_A=current, load_V=seen, drop_V=supply-seen,
                                     return_rise_V=float(v[m]), power_W=current*seen)
        if len(loads)==1:
            result.update(load_V=seen, drop_V=supply-seen, return_rise_V=float(v[m]), loop_ohm=(supply-seen)/current)
    power_error = abs(supply*injected-delivered-total_loss)/(supply*sum(a for _,_,a in loads.values()))
    result["loss_W"] = total_loss
    result["checks"] = dict(relative_kcl=kcl, relative_power=power_error, relative_volume=coverage,
                            relative_surface=surface["relative_surface_error"])
    if max(kcl,power_error)>1e-6:
        warnings.append("Conservation error above 1e-6. Inspect conditioning and mesh refinement.")
    if out is not None:
        out = Path(out)
        out.mkdir(parents=True,exist_ok=True)
        _write(out/"solid.vtu",xyz,tets,tags,terminals,v[dofs],active[dofs],j,loss,heat,resistivity)
    if heat is not None:
        heat.report(result,out)
        if heat.coupled:
            result["model"]="3D steady electrothermal copper conduction"
            result["rho_range_ohm_m"]=[float(resistivity.min()),float(resistivity.max())]
        if domain is not None:
            result["model"]="3D copper and laminate heat transfer with DC conduction"
    return result
