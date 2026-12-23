"""Offline layout selection over the same copper polygons used by the solvers."""
import json
import re
from pathlib import Path

import shapely as sh

from .board import Board


def candidates(names):
    """Require unambiguous, case-sensitive mates in the same naming style."""
    names=set(names)
    pairs=[]
    for p in names:
        match=re.fullmatch(r"(.+?)([Pp+]|POS)(\d*(?:\[\d+\])?)",p)
        if not match:
            continue
        prefix,mark,tail=match.groups()
        # Do not treat ordinary final letters (e.g. UP/UN) as polarities.
        if mark in ("P","p") and not (prefix[-1] in "_-./:" or prefix[-1].isdigit()
                                      or prefix.upper().endswith(("TX","RX","DQ","DQS","CLK","CK","DP"))):
            continue
        n=prefix+{"P":"N","p":"n","+":"-","POS":"NEG"}[mark]+tail
        if n in names:
            pairs.append([p,n])
    def natural(pair):
        return [int(k) if k.isdigit() else k for k in re.split(r"(\d+)",pair[0])]
    return sorted(pairs,key=natural)


def _path(poly):
    def ring(r):
        return "M"+" ".join(f"{x:.12g},{y:.12g}" for x,y in r.coords)+"Z"
    return "".join(ring(p.exterior)+"".join(map(ring,p.interiors)) for p in sh.get_parts(poly))


def solve(spec,out):
    board=Board(spec)
    inv=board.inventory()
    nets=sorted(inv["named_nets"])
    if not nets:
        raise ValueError("No assigned copper.")
    board.build(set(nets))
    from .connectivity import export
    graph=export(board,out)
    pins=[]
    for name,((net,layer),pad) in board.contacts.items():
        pins.append(dict(name=name,net=net,layers=[layer],xy=list(pad.centroid.coords[0]),
                         path=_path(pad),unique=len(board.pads[name])==1))
    drills=[]
    for v in board.barrels:
        drill=dict(name=v.name,net=v.net,layers=v.layers,xy=list(v.center),drill_mm=v.drill,land_layers=v.land_layers,
                   plated_layers=v.plated_layers,backdrill=v.backdrill,backdrills=v.backdrills)
        drills.append(drill)
        if v.name in board.pads:
            pins.append(dict(**drill,path=_path(v.bore),unique=len(board.pads[v.name])==1))
    signals=candidates(nets)
    shapes=[dict(net=n,layer=l,path=_path(g),area=g.area) for (n,l),g in board.copper.items()]
    shapes.sort(key=lambda row:-row["area"])
    warnings=["Pair candidates follow net names. Check polarity, physical lane order and planes before solving."]
    if inv["unmodeled"]:
        warnings.append("Features excluded from view: "+str(inv["unmodeled"]))
    if graph["split_nets"]:
        warnings.append("Multiple copper groups on "+", ".join(graph["split_nets"]))
    result=dict(split_nets=graph["split_nets"],unresolved=graph["unresolved"],board=str(board.path),sha256=board.digest,layers=board.layers,inventory=inv,
                bounds_mm=sh.total_bounds(list(board.copper.values())).tolist(),
                pins=[{k:v for k,v in p.items() if k!="path"} for p in pins],drills=drills,
                pair_candidates=signals,net_count=len(nets),pin_count=len(pins),warnings=warnings)
    counts=[dict(net=n,count=len(row["components"]),length=sum(v["track_mm"] for v in row["layers"].values()))
            for n,row in graph["nets"].items()]
    data=dict(result,connectivity=counts,nets=nets,pins=pins,shapes=shapes,
              overrides={k:spec[k] for k in ("via_padstacks","thickness_mm_by_layer","z_mm_by_layer") if k in spec})
    template=Path(__file__).with_suffix(".html").read_text(encoding="utf8")
    html=template.replace("__DATA__",json.dumps(data,allow_nan=False).replace("<","\\u003c"))
    (Path(out)/"report.html").write_text(html,encoding="utf8")
    return result
