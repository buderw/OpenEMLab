"""Experimental Allegro SKILL route exchange for straight microstrip coupons."""
import csv
from collections import defaultdict
from html import escape
import json
import math
from pathlib import Path
from tempfile import TemporaryDirectory

from . import routebank, routes
from .board import _positive, GRID


_UNITS = {"mm": 1., "millimeters": 1., "millimeter": 1., "mils": .0254, "mil": .0254,
          "inches": 25.4, "inch": 25.4, "microns": .001, "micron": .001}


def _label(s):
    if not isinstance(s, str) or not s.strip() or not s.isprintable() or "\\" in s or '"' in s:
        raise ValueError("Expected a printable label without quotes or backslashes")
    return s


def _read(path):
    if path.suffix.lower() != ".csv":
        raise ValueError("Use the CSV from bridges/allegro.il, not a native .brd file")
    with path.open(encoding="utf-8-sig", newline="") as stream:
        try:
            rows = list(csv.reader(stream, strict=True))
        except csv.Error as exc:
            raise ValueError("Malformed Allegro CSV") from exc
    if len(rows)<3 or len(rows[0])!=3 or rows[0][:2]!=["OpenEMLab","1"]:
        raise ValueError("Expected a nonempty OpenEMLab v1 route export")
    if rows[-1]!=["end",str(len(rows)-2)]:
        raise ValueError("Incomplete route export or incorrect record count")
    units = rows[0][2].lower()
    if units not in _UNITS:
        raise ValueError("Unrecognized Allegro units")

    def coord(v):
        x = float(v)*_UNITS[units]
        if not math.isfinite(x) or abs(x)>1e6:
            raise ValueError("Invalid route coordinate")
        return round(x, 6)

    nets = defaultdict(lambda: dict(lines=[], pins=[], unsupported=[]))
    for i,row in enumerate(rows[1:-1], 2):
        if not row or len(row)!={"line":8, "pin":6, "unsupported":3}.get(row[0]):
            raise ValueError(f"Unexpected record on row {i}")
        data = nets[_label(row[1])]
        if row[0]=="line":
            w,x,y,u,v = map(coord,row[3:])
            _positive(w, "trace width")
            if (x,y)==(u,v):
                raise ValueError("Zero-length segment")
            data["lines"].append((_label(row[2]),w,x,-y,u,-v))
        elif row[0]=="pin":
            data["pins"].append(dict(pin=_label(row[2])+"."+_label(row[3]),
                                     xy_mm=[coord(row[4]), -coord(row[5])]))
        else:
            data["unsupported"].append(_label(row[2]))
    return units, dict(nets)


def _coupon(spec,nets,folder):
    if spec.get("assume_solid_plane") is not True:
        raise ValueError("Coupon generation requires explicit assume_solid_plane=true")
    pairs = spec.get("nets")
    if (not isinstance(pairs,list) or not 1<=len(pairs)<=16 or
            any(not isinstance(p,list) or len(p)!=2 for p in pairs)):
        raise ValueError("Supply 1 to 16 ordered [P,N] pairs in nets")
    names = [_label(n) for p in pairs for n in p]
    ref = _label(spec.get("reference_net"))
    if set(nets)!=set(names) or len(set(names+[ref]))!=len(names)+1:
        raise ValueError("Export exactly the selected signal nets. Require distinct signals and reference.")
    layer = _label(spec.get("signal_layer"))
    if any(v["unsupported"] for v in nets.values()):
        raise ValueError("Unsupported routes or objects. Run inventory to identify vias, arcs or shapes.")
    if any(not v["lines"] for v in nets.values()):
        raise ValueError("Missing signal segment")
    lines = [(k,*line[1:]) for k,name in enumerate(names,1) for line in nets[name]["lines"]]
    if any(line[0]!=layer for v in nets.values() for line in v["lines"]):
        raise ValueError("All conductors must be on the specified signal_layer")
    h,t,r,er = [_positive(spec.get(k), k) for k in
                ("height_mm","thickness_mm","reference_thickness_mm","er")]
    df = spec.get("tan_delta")
    if er<1 or type(df) not in (int,float) or not 0<=df<1 or min(t,r,h)<GRID:
        raise ValueError("Invalid dielectric or thickness")
    margin = 5*h + max(line[1] for line in lines)
    xs = [x for row in lines for x in row[2::2]]
    ys = [y for row in lines for y in row[3::2]]
    a,b,c,d = min(xs)-margin, min(ys)-margin, max(xs)+margin, max(ys)+margin
    points = f"(pts (xy {a} {b}) (xy {c} {b}) (xy {c} {d}) (xy {a} {d}))"
    board = [f"""(kicad_pcb (version 20240108) (generator "OpenEMLab_assumed_plane")
    (general (thickness {t+h+r}))
    (layers (0 "F.Cu" signal) (31 "B.Cu" signal) (44 "Edge.Cuts" user))
    (setup (stackup
      (layer "F.Cu" (type "copper") (thickness {t}))
      (layer "dielectric 1" (type "core") (thickness {h}) (epsilon_r {er}) (loss_tangent {df}))
      (layer "B.Cu" (type "copper") (thickness {r}))))
    (gr_rect (start {a} {b}) (end {c} {d}) (stroke (width 0.05) (type default)) (fill none) (layer "Edge.Cuts"))"""]
    board.extend(f'(net {i} "{n}")' for i,n in enumerate(["",*names,ref]))
    board.extend(f'(segment (start {x} {y}) (end {u} {v}) (width {w}) (layer "F.Cu") (net {k}))'
                 for k,w,x,y,u,v in lines)
    board.append(f'(zone (net {len(names)+1}) (net_name "{ref}") (layer "B.Cu") '
                 f'(polygon {points}) (filled_polygon (layer "B.Cu") {points})))')
    with TemporaryDirectory() as tmp:
        path = Path(tmp)/"coupon.kicad_pcb"
        path.write_text("\n".join(board)+"\n", encoding="utf8")
        multi = len(pairs)>1
        extractor = routebank.extract if multi else routes.extract
        model = extractor(dict(board=str(path), reference_net=ref, nets=pairs if multi else names))
        for i,name in enumerate(names):
            ends = model["route_metadata"]["ports_xy_mm"][i::len(names)]
            for pin in nets[name]["pins"]:
                if min(math.dist(pin["xy_mm"],end) for end in ends)>2*GRID:
                    raise ValueError(f"Pin {pin['pin']} is not at a route endpoint")
        (folder/"imported.kicad_pcb").write_bytes(path.read_bytes())
    return {k:v for k,v in model.items() if k.endswith("_mm")}


def solve(spec,out):
    out = Path(out)
    out.mkdir(parents=True,exist_ok=True)
    path = Path(spec["file"])
    if path.resolve() in {(out/f).resolve() for f in ("paths.csv","imported.kicad_pcb","report.html")}:
        raise ValueError("Choose a separate output folder")
    mode = spec.get("mode","inventory")
    if mode not in ("inventory","coupon"):
        raise ValueError("Choose inventory or coupon")
    if (out/"imported.kicad_pcb").exists() and mode=="inventory":
        raise ValueError("Choose an inventory folder without a previous coupon")
    units,nets = _read(path)
    warnings = ["Experimental SKILL exchange. Inventory covers exported signal records only.",
                "Lengths sum straight segments only. Pin coordinates use the exported origin with Y inverted."]
    result = dict(mode=mode, source_units=units, signal_count=len(nets), warnings=warnings, nets={})
    if mode=="coupon":
        warnings.insert(0,"ASSUMED solid return and supplied stackup. No plane, pad, launch or via extraction.")
        result["geometry"] = _coupon(spec,nets,out)
        result["assumptions"] = spec
    with (out/"paths.csv").open("w", encoding="utf8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["net","straight_segments","straight_length_mm","pin_count","unsupported_count"])
        for name,data in nets.items():
            length = math.fsum(math.hypot(u-x,v-y) for _,_,x,y,u,v in data["lines"])
            safe = "'"+name if name.lstrip().startswith(("=","+","-","@")) else name
            writer.writerow([safe,len(data["lines"]),length,len(data["pins"]),len(data["unsupported"])])
            result["nets"][name] = dict(straight_length_mm=length, pins=data["pins"],
                                        layers=sorted({l[0] for l in data["lines"]}),
                                        unsupported=data["unsupported"])
    page = '<!doctype html><meta charset=utf-8><title>Allegro route exchange</title>'
    page += '<style>body{max-width:960px;margin:auto;font:16px system-ui;color:#112e47}p{color:#8f4110}</style>'
    page += '<h1>Allegro route exchange</h1>'+''.join(f"<p>{escape(w)}</p>" for w in warnings)
    page += '<pre>'+escape(json.dumps(result,indent=2))+'</pre>'
    (out/"report.html").write_text(page,encoding="utf8")
    return result
