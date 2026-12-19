"""Net-level copper connectivity and layer inventory for imported and native boards."""
from collections import defaultdict
import json
from pathlib import Path

import shapely as sh

from .board import GRID, _items, _value, _xy
from .audit import _arc_mm
from math import dist


def inventory(board):
    """Join physical islands through retained lands only. Keep ambiguous terminals visible."""
    shapes, keys, by_layer = [], [], defaultdict(list)
    nets = {}
    for (net, layer), copper in sorted(board.copper.items()):
        row = nets.setdefault(net, dict(layers={}, components=[]))
        thickness = board.thickness.get(layer)
        row["layers"][layer] = dict(area_mm2=copper.area, track_mm=0.,
                                    foil_volume_mm3=None if thickness is None else thickness*copper.area)
        for island in sh.get_parts(copper):
            if island.area:
                by_layer[layer].append(len(shapes))
                shapes.append(island)
                keys.append((net,layer))
    trees = {layer:sh.STRtree([shapes[i] for i in ids]) for layer,ids in by_layer.items()}
    parent = list(range(len(shapes)))

    def root(i):
        while i != parent[i]:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    def hits(net, layer, geom):
        if layer in trees:
            for local in trees[layer].query(geom, predicate="dwithin", distance=GRID):
                i = by_layer[layer][local]
                if keys[i][0] == net:
                    yield i

    for kind in ("segment","arc"):
        for track in _items(board.root,kind):
            net = board.net(track)
            if net in nets:
                layer = str(_value(track,"layer"))
                length = (_arc_mm(track) if kind == "arc" else dist(_xy(track,"start"),_xy(track,"end")))
                nets[net]["layers"][layer]["track_mm"] += length
    pins, barrels, unresolved = {}, {}, set()
    for via in board.barrels:
        land_hits = [list(hits(via.net,layer,via.bore)) for layer in via.land_layers
                     if layer in via.plated_layers]
        if not land_hits or not all(land_hits):
            unresolved.add(via.name)
            continue
        ids = [i for found in land_hits for i in found]
        for i in ids[1:]:
            parent[root(i)] = root(ids[0])
        barrels[via.name] = ids[0]
        if via.name in board.pads:
            pins[via.name] = ids[0]
    for name, ((net,layer),shape) in board.contacts.items():
        ids = [i for i in hits(net,layer,shape) if shapes[i].intersection(shape).area > 0]
        if len(ids) == 1:
            pins[name] = ids[0]
        else:
            unresolved.add(name)
    unresolved.update(name for name,pads in board.pads.items() if len(pads) != 1)
    groups = {}
    for i,(net,layer) in enumerate(keys):
        key = root(i)
        if key not in groups:
            groups[key] = dict(area_mm2=0., layers=[], pins=[], barrels=[])
            nets[net]["components"].append(groups[key])
        row = groups[key]
        row["area_mm2"] += shapes[i].area
        if layer not in row["layers"]:
            row["layers"].append(layer)
    for name,i in pins.items():
        if name not in unresolved:
            groups[root(i)]["pins"].append(name)
    for name,i in barrels.items():
        groups[root(i)]["barrels"].append(name)
    return dict(sha256=board.digest, layers=board.layers, thickness_mm=board.thickness,
                depth_mm=board.z, nets=nets, unresolved=sorted(unresolved),
                split_nets=sorted(n for n,v in nets.items() if len(v["components"])>1),
                excluded=board.inventory()["unmodeled"])


def export(board, out):
    data = inventory(board)
    (Path(out)/"connectivity.json").write_text(json.dumps(data, indent=2, allow_nan=False),
                                               encoding="utf8")
    return data
