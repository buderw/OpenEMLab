"""Prepare a solver-only RDQS0 via window from Antmicro's LPDDR5 testbed.

Use a local checkout of https://github.com/antmicro/lpddr5-testbed at
cea331b8c5e3f1c47fce71aa02077f7295c96107 (Apache-2.0). No network access.
Run python -m benchmarks.lpddr5_window runs/lp5src/lpddr5-testbed.kicad_pcb
then python -m emlab cutout runs/lp5/fine.json -o runs/lp5/fine.
"""
import argparse
import hashlib
from pathlib import Path
from emlab.board import Board, _items, _get, _xy, _value
from shapely.affinity import affine_transform
import shapely as sh
import sexpdata as sx
import json

WINDOWS = {
    "original": (157.59,86.22,159.68,87.78),
    "wide": (157.0,86.22,160.3,87.78),
    "second": (157.94,91.20,161.10,93.75),
    "bridge": (157.66,87.78,159.66,91.20),
    "joined": (157.59,86.22,161.10,93.75),
}


def export_window(b,folder,bounds,barrels,*,allow_pad_copper=()):
    folder.mkdir(parents=True,exist_ok=True)
    left,top,right,bottom = bounds
    rect = sh.box(left,top,right,bottom)
    def rotate(p):
        return sh.set_precision(affine_transform(p,[0,1,-1,0,-top,right]),1e-6)
    copper = {k:rotate(p.intersection(rect)) for k,p in b.copper.items() if p.intersection(rect).area}
    if any(p.intersects(rect) and name not in allow_pad_copper for name,(_,p) in b.contacts.items()):
        raise ValueError("Unexpected component pad inside via window.")
    board = folder/"window.kicad_pcb"
    lines = ["(kicad_pcb",sx.dumps(_get(b.root,"layers")), "(setup "+sx.dumps(_get(_get(b.root,"setup"),"stackup"))+")"]
    ids = {net:j for j,net in enumerate(sorted({k[0] for k in copper}),1)}
    for net,num in ids.items():
        lines.append(f'(net {num} "{net}")')
    for via in _items(b.root,"via"):
        p = sh.Point(_xy(via,"at"))
        if not rect.contains(p):
            continue
        x,y=rotate(p).coords[0]
        lines.append(f'(via (at {x} {y}) (size {_value(via,"size")}) (drill {_value(via,"drill")}) (layers "F.Cu" "B.Cu") (net {ids[b.net(via)]}))')
    for (net,layer),shape in copper.items():
        lines.append(f'(zone (net {ids[net]}) (layer "{layer}")')
        for triangle in sh.get_parts(sh.constrained_delaunay_triangles(shape)):
            pts = " ".join(f"(xy {x:.6f} {y:.6f})" for x,y in list(triangle.exterior.coords)[:-1])
            lines.append(f'(filled_polygon (layer "{layer}") (pts {pts}))')
        lines.append(")")
    board.write_text("\n".join(lines+[')']))
    child=Board(dict(board=board))
    child.build(set(ids))
    if child.copper.keys()!=copper.keys() or len(child.barrels)!=barrels:
        raise ValueError("Unexpected copper or barrel inventory.")
    error=sum(child.copper[k].symmetric_difference(p).area for k,p in copper.items())
    print("area difference",error)
    if error >= 1e-5:
        raise ValueError("Clipped copper comparison failed.")
    return board


def crop(b, folder, window="original"):
    left,top,right,bottom=WINDOWS[window]
    board=export_window(b,folder,WINDOWS[window],{"joined":8,"bridge":0}.get(window,4))
    spec=dict(board=board.as_posix(),nets=["/LPDDR5/LPDDR5_B.RDQS0_"+s for s in "PN"],
              reference_net="GND",bounds_mm=[0,0,round(bottom-top,6),round(right-left,6)],near_layers=["B.Cu","In4.Cu"],
              far_layers=["F.Cu","In1.Cu"],mesh_mm=.36,air_mm=.35,curve_tolerance_mm=.012,
              large_mesh=True,backend="auto",frequency_hz=[1e9,3e9,6e9])
    if window=="second":
        spec["near_layers"],spec["far_layers"]=spec["far_layers"],spec["near_layers"]
    if window=="bridge":
        spec["near_layers"]=spec["far_layers"]
    if window=="joined":
        spec["far_layers"]=spec["near_layers"]
    for name,mm in (("coarse",.36),("medium",.27),("fine",.20)):
        study=dict(spec,mesh_mm=mm,frequency_hz=[i*5e8 for i in range(6,17)])
        (folder/(name+".json")).write_text(json.dumps(study,indent=2))
    for name,options in (("vertical",dict(cells_per_ply=2)),("three",dict(cells_per_ply=3)),("open",dict(sidewalls="radiation")),
                         ("profile",dict(port_mode="quasi_tem"))):
        (folder/(name+".json")).write_text(json.dumps(dict(study,**options),indent=2))


def load_board(path):
    # This crop is specific to this revision. The copper text at y=67.95
    # and footprint graphics near y=65 lie outside the window. Never apply
    # this exception to a different design or a different revision.
    data=path.read_bytes()
    digest="0599e2f4bd58646c383337e14e19ac4b8eecf3604baff3d492a6391f260c89e2"
    if digest not in {hashlib.sha256(d).hexdigest() for d in (data,data.replace(b"\r\n",b"\n"))}:
        raise ValueError("Use the pinned Antmicro board revision.")
    source=Board(dict(board=path))
    inventory=source.inventory()
    if inventory["unmodeled"]!={"gr_text":1,"fp_poly":23}:
        raise ValueError("Unexpected copper graphics.")
    source.build(set(inventory["named_nets"]))
    return source


if __name__=="__main__":
    args=argparse.ArgumentParser(description=__doc__)
    args.add_argument("board",type=Path)
    args.add_argument("--out",type=Path,default=Path("runs/lp5"))
    args.add_argument("--all",action="store_true",help="Also prepare the wider control and second transition.")
    options=args.parse_args()
    source=load_board(options.board)
    crop(source,options.out)
    if options.all:
        for window in ("wide","second","joined","bridge"):
            crop(source,options.out/window,window)
