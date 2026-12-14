'''Strict IPC-2581C planar coupon adapter for OpenEMLab's KiCad geometry reader.'''
from collections import defaultdict
import csv
from html import escape
import json
import math
from pathlib import Path
from tempfile import TemporaryDirectory
import xml.etree.ElementTree as ET

import shapely as sh

from .board import Board, GRID, _positive


def _one(parent,tag):
    items=parent.findall(tag)
    if len(items)!=1:
        raise ValueError(f"Expected one {tag}")
    return items[0]


def _only(parent,*tags):
    for node in parent:
        if node.tag not in tags:
            raise ValueError(f"Unsupported {node.tag} in {parent.tag}")


def _number(value):
    x=float(value)
    if not math.isfinite(x):
        raise ValueError("Expected finite IPC value")
    return x


def _scale(element):
    value={"MILLIMETER":1.,"INCH":25.4,"MICRON":.001}.get(element.get("units"))
    if not value:
        raise ValueError("Unsupported or missing IPC units")
    return value


def _stack(data,spec,scale):
    layers={}
    for layer in data.findall("Layer"):
        name=layer.attrib["name"]
        _only(layer,"SpecRef")
        if layer.get("polarity")!="POSITIVE" or name in layers:
            raise ValueError("Expected unique positive layers")
        layers[name]=layer
    stack=_one(data,"Stackup")
    group=_one(stack,"StackupGroup")
    _only(group,"StackupLayer","SpecRef")
    seq=group.findall("StackupLayer")
    if len(seq)<3 or len(seq)%2==0 or len(seq)>63:
        raise ValueError("Use a flat stack with alternating copper and dielectric")
    names=[node.attrib["layerOrGroupRef"] for node in seq]
    if set(names)!=set(layers) or len(set(names))!=len(names):
        raise ValueError("Stack must include every declared layer exactly once")
    if any(x.get("sequence") is not None for x in seq):
        indices=[int(x.attrib["sequence"]) for x in seq]
        if sorted(set(indices))!=indices:
            raise ValueError("Stackup sequence conflicts with document order")
    materials=spec.get("dielectrics",{})
    if set(materials)-set(names[1::2]):
        raise ValueError("Unknown dielectric override")
    rows=[]
    declarations=[]
    stacklines=[]
    mapping={}
    for i,node in enumerate(seq):
        _only(node,"SpecRef")
        thickness=_positive(scale*_number(node.attrib["thickness"]),"layer thickness")
        name=names[i]
        layer=layers[name]
        kind=layer.get("layerFunction")
        extra=""
        er=loss=None
        if i%2:
            if kind not in ("DIELCORE","DIELPREG","DIELBASE"):
                raise ValueError("Expected dielectric ply")
            target=f"dielectric {1+i//2}"
            typ="prepreg" if kind=="DIELPREG" else "core"
            if name in materials:
                er=_positive(materials[name]["er"],"er")
                loss=_number(materials[name]["tan_delta"])
                if er<1 or not 0<=loss<=1:
                    raise ValueError("Invalid dielectric values")
                extra=f" (epsilon_r {er}) (loss_tangent {loss})"
        else:
            expected="TOP" if i==0 else "BOTTOM" if i==len(seq)-1 else "INTERNAL"
            if kind not in ("SIGNAL","CONDUCTOR","PLANE","CONDFOIL") or layer.get("side")!=expected:
                raise ValueError("Incorrect conductor type or stack side")
            index=31 if expected=="BOTTOM" else i//2
            target={0:"F.Cu",31:"B.Cu"}.get(index,f"In{index}.Cu")
            typ="copper"
            declarations.append(f'({index} "{target}" signal)')
            mapping[name]=target
        stacklines.append(f'(layer "{target}" (type "{typ}") (thickness {thickness}){extra})')
        rows.append(dict(source=name,layer=target,kind=typ,thickness_mm=thickness,er=er,tan_delta=loss))
    height=sum(r["thickness_mm"] for r in rows)
    for parent,key in [(stack,"overallThickness"),(group,"thickness")]:
        if not math.isclose(_number(parent.attrib[key])*scale,height,abs_tol=GRID):
            raise ValueError("Declared stack thickness differs from layer sum")
    header=['(kicad_pcb (version 20240108) (generator "OpenEMLab")',f'(general (thickness {height}))',
            '(layers '+" ".join(declarations)+' (44 "Edge.Cuts" user))',
            '(setup (stackup '+" ".join(stacklines)+'))','(net 0 "")']
    return rows,mapping,header


def _convert(spec):
    text=Path(spec["file"]).read_text(encoding="utf-8-sig")
    if "<!DOCTYPE" in text or "<!ENTITY" in text or "\x00" in text:
        raise ValueError("Use UTF-8 XML without DTDs or entities")
    try:
        root=ET.fromstring(text)
    except ET.ParseError as exc:
        raise ValueError("Invalid IPC XML") from exc
    namespace="{http://webstds.ipc.org/2581}"
    if root.tag!=namespace+"IPC-2581" or root.get("revision")!="C":
        raise ValueError("Expected IPC-2581 revision C")
    for node in root.iter():
        if not node.tag.startswith(namespace):
            raise ValueError("Foreign XML namespace")
        node.tag=node.tag[len(namespace):]
    ecad=_one(root,"Ecad")
    scale=_scale(_one(ecad,"CadHeader"))
    data=_one(ecad,"CadData")
    _only(data,"Layer","Stackup","Step")
    step=_one(data,"Step")
    _only(step,"Datum","Profile","LayerFeature","LogicalNet","NonstandardAttribute")
    if step.get("type","BOARD")!="BOARD" or step.get("stackupRef") not in (None,_one(data,"Stackup").get("name")):
        raise ValueError("Expected a single board and matching stack")
    rows,layers,output=_stack(data,spec,scale)
    def xy(node,keys=("x","y"),offset=(0.,0.)):
        x,y=[_number(node.attrib[key])*scale for key in keys]
        return x+offset[0],-y+offset[1]
    if xy(_one(step,"Datum"))!=(0.,0.):
        raise ValueError("Only zero datum is supported")
    def contour(node,offset):
        _only(node,"Polygon","Cutout")
        def ring(poly):
            _only(poly,"PolyBegin","PolyStepSegment","FillDesc")
            if any(v.get("fillProperty")!="FILL" for v in poly.findall("FillDesc")):
                raise ValueError("Only solid fills are supported")
            coords=[xy(p,offset=offset) for p in [_one(poly,"PolyBegin"),*poly.findall("PolyStepSegment")]]
            if len(coords)<4 or coords[0]!=coords[-1]:
                raise ValueError("Expected closed ring")
            return coords
        poly=sh.Polygon(ring(_one(node,"Polygon")),[ring(p) for p in node.findall("Cutout")])
        if not poly.is_valid or poly.area<=0:
            raise ValueError("Invalid polygon or cutout")
        return poly
    profile=contour(_one(step,"Profile"),(0.,0.))
    for ring in [profile.exterior,*profile.interiors]:
        for a,b in zip(ring.coords,ring.coords[1:]):
            output.append(f'(gr_line (start {a[0]} {a[1]}) (end {b[0]} {b[1]}) (stroke (width 0.05) (type default)) (layer "Edge.Cuts"))')
    def linewidth(desc,factor):
        if desc.get("lineEnd")!="ROUND" or desc.get("lineProperty","SOLID")!="SOLID":
            raise ValueError("Use round solid traces")
        return _positive(_number(desc.attrib["lineWidth"])*factor,"width")
    widths={}
    for dictionary in root.findall("Content/DictionaryLineDesc"):
        for entry in dictionary.findall("EntryLineDesc"):
            key=entry.attrib["id"]
            if key in widths:
                raise ValueError("Duplicate line description")
            widths[key]=linewidth(_one(entry,"LineDesc"),_scale(dictionary))
    nets={}
    regions=defaultdict(list)
    for block in step.findall("LayerFeature"):
        layer=layers.get(block.get("layerRef"))
        if not layer:
            raise ValueError("Feature on non-copper or unknown layer")
        _only(block,"Set")
        for group in block:
            _only(group,"Features","NonstandardAttribute")
            net=group.get("net","")
            if not net.strip() or group.get("polarity","POSITIVE")!="POSITIVE" or group.get("componentRef"):
                raise ValueError("Each set needs a named positive board net")
            if not group.findall("Features"):
                raise ValueError("Empty feature set")
            quoted=json.dumps(net,ensure_ascii=False)
            if net not in nets:
                nets[net]=len(nets)+1
                output.append(f'(net {nets[net]} {quoted})')
            for feature in group.findall("Features"):
                _only(feature,"Location","Contour","Line")
                location=xy(_one(feature,"Location")) if feature.find("Location") is not None else (0.,0.)
                items=[v for v in feature if v.tag!="Location"]
                if len(items)!=1:
                    raise ValueError("Expected one geometry per Features")
                obj=items[0]
                if obj.tag=="Line":
                    if len(obj)!=1 or obj[0].tag not in ("LineDesc","LineDescRef"):
                        raise ValueError("Expected one line description")
                    w=(linewidth(obj[0],scale) if obj[0].tag=="LineDesc" else widths[obj[0].attrib["id"]])
                    a,b=[xy(obj,(key+"X",key+"Y"),location) for key in ("start","end")]
                    if a==b:
                        raise ValueError("Degenerate line")
                    geom=sh.LineString([a,b]).buffer(w/2)
                    output.append(f'(segment (start {a[0]} {a[1]}) (end {b[0]} {b[1]}) (width {w}) (layer "{layer}") (net {nets[net]}))')
                else:
                    geom=contour(obj,location)
                    # Triangles preserve holes in the filled-polygon representation.
                    patches=sh.get_parts(sh.constrained_delaunay_triangles(geom)) if geom.interiors else [geom]
                    for patch in patches:
                        points=" ".join(f"(xy {x} {y})" for x,y in patch.exterior.coords[:-1])
                        output.append(f'(zone (net {nets[net]}) (net_name {quoted}) (layer "{layer}") (hatch edge 0.5) '
                                      f'(polygon (pts {points})) (filled_polygon (layer "{layer}") (pts {points})))')
                if not profile.covers(geom):
                    raise ValueError("Copper outside board profile")
                regions[net,layer].append(geom)
    if not regions:
        raise ValueError("No copper features")
    return "\n".join(output+[')','']),rows,regions


def solve(spec,out=None):
    try:
        text,rows,regions=_convert(spec)
    except KeyError as exc:
        raise ValueError(f"Missing value or unknown reference {exc}") from exc
    with TemporaryDirectory() as tmp:
        path=Path(tmp)/"converted.kicad_pcb"
        path.write_text(text,encoding="utf8")
        board=Board(dict(board=path)).build({net for net,_ in regions})
        if set(board.copper)!=set(regions):
            raise ValueError("Net or layer mismatch")
    records=[]
    for (net,layer),shapes in regions.items():
        source=sh.union_all(shapes)
        imported=board.copper[net,layer]
        error=source.symmetric_difference(imported).area
        if error>max(source.area*1e-5,source.length*GRID) or len(sh.get_parts(source))!=len(sh.get_parts(imported)):
            raise ValueError("Geometry changed during conversion")
        records.append(dict(net=net,layer=layer,area_mm2=imported.area,area_error_mm2=error))
    result=dict(net_count=len({net for net,_ in regions}),layer_count=(len(rows)+1)//2,
                copper_area_mm2=sum(v["area_mm2"] for v in records),
                max_area_error_mm2=max(v["area_error_mm2"] for v in records),stackup=rows,copper=records,
                warnings=["Planar simulation geometry only. Y is reversed. Dielectric constants come from study settings. No pads, vias, components or manufacturing output."])
    if out is not None:
        out=Path(out)
        out.mkdir(exist_ok=True,parents=True)
        (out/"imported.kicad_pcb").write_text(text,encoding="utf8")
        with (out/"stackup.csv").open("w",newline="",encoding="utf8") as stream:
            writer=csv.DictWriter(stream,fieldnames=list(rows[0]))
            writer.writeheader()
            for row in rows:
                name=row["source"]
                writer.writerow(dict(row,source="'"+name if name.lstrip().startswith(("=","+","-","@")) else name))
        (out/"report.html").write_text('''<!doctype html><html lang=en><meta charset=utf-8>
<title>OpenEMLab IPC geometry</title><style>body{max-width:960px;margin:4vw auto;background:#eff5fa;color:#123047;
font:16px system-ui}pre{white-space:pre-wrap;background:white;padding:2em}</style><b>OPENEMLAB / IPC-2581 C</b>
<h1>Planar copper import</h1><p>Inspect every net and layer before solving. Area errors measure the symmetric difference after reimport.</p>
<pre>'''+escape(json.dumps(result,indent=2))+'</pre></html>',encoding="utf8")
    return result
