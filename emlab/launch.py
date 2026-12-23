"""Lumped circuit ports via oriented Nedelec edge integrals in exterior air."""
import numpy as np
import shapely as sh
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra


def terminal(board, spec, entry, net, mesh, basis, free, pec, depths, labels):
    pin = entry.get("pin")
    if set(entry)-{"pin","return_pin"} or pin not in board.contacts:
        raise ValueError("Launch needs one named SMD pin and optional return_pin.")
    (name,layer),pad = board.contacts[pin]
    box = sh.box(*spec["bounds_mm"])
    if name!=net or layer not in (board.layers[0],board.layers[-1]) or not box.covers(pad):
        raise ValueError("Launch pin must match the signal and lie inside the window on an outer foil.")
    ref = spec["reference_net"]
    candidates = {key:p for key,(pair,p) in board.contacts.items()
                  if pair==(ref,layer) and box.covers(p)}
    for via in board.barrels:
        if (via.net==ref and layer in via.land_layers and box.contains(via.bore)
                and via.name not in spec.get("open_return_barrels",[])):
            candidates[via.name] = via.bore
    target = entry.get("return_pin")
    if target is None and candidates:
        target = min(candidates,key=lambda k:(pad.distance(candidates[k]),k))
    if target not in candidates:
        raise ValueError("No matching return pad or plated reference via on the launch face.")
    xyz = mesh.p.T*1000
    h = depths[layer]
    sign = -1 if layer==board.layers[0] else 1
    dz = (xyz[:,2]-h)*sign
    lift = dz[dz>1e-8].min()
    surface = np.unique(mesh.facets[:,pec])
    surface = surface[abs(dz[surface])<1e-8]

    def node(shape):
        candidates = surface[sh.intersects_xy(shape.buffer(2e-6),*xyz[surface,:2].T)]
        if not len(candidates):
            raise ValueError("Mesh misses launch electrode. Refine the pad.")
        return int(candidates[np.linalg.norm(xyz[candidates,:2]-shape.centroid.coords[0],axis=1).argmin()])

    start,stop = node(pad),node(candidates[target])
    a,b = mesh.edges
    valid = np.isin(basis.edge_dofs[0],free)
    air = abs(dz-lift)<1e-8
    vertical = np.linalg.norm(xyz[a,:2]-xyz[b,:2],axis=1)<1e-8
    terminal = np.isin(np.arange(len(xyz)),[start,stop])
    valid &= ((air[a]&air[b]) | (vertical&((terminal[a]&air[b])|(terminal[b]&air[a]))))
    edges = np.flatnonzero(valid)
    weights = np.linalg.norm(xyz[a[edges]]-xyz[b[edges]],axis=1)
    graph = coo_matrix((weights,(a[edges],b[edges])),shape=(len(xyz),)*2).tocsr()
    dist,prev = dijkstra(graph,directed=False,indices=start,return_predecessors=True)
    if not np.isfinite(dist[stop]) or stop==start:
        raise ValueError("No free exterior path for launch.")
    lookup = {(a[i],b[i]):basis.edge_dofs[0,i] for i in edges}
    path = [stop]
    drive = np.zeros(basis.N)
    while path[-1]!=start:
        v = path[-1]
        u = int(prev[v])
        drive[lookup[min(u,v),max(u,v)]] = 1 if u<v else -1
        path.append(u)
    info = dict(net=net,signal=layer,reference=layer,references=[layer],port_mode="lumped",
                pin=pin,return_pin=target,position_mm=xyz[start].tolist(),
                path_mm=xyz[path[::-1]].tolist(),length_mm=float(dist[stop]))
    return drive[free],int(labels[start]),int(labels[stop]),info
