'''Strict IPC-2581C board adapter for OpenEMLab's KiCad geometry reader.'''
from collections import defaultdict
import csv
from html import escape
import json
import math
from pathlib import Path
from tempfile import TemporaryDirectory
import xml.etree.ElementTree as ET

import numpy as np
import shapely as sh
from shapely import affinity

from .board import Board, GRID, _positive, _arc_track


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


_AUX={"SILKSCREEN","SOLDERMASK","SOLDERPASTE","PASTEMASK","LEGEND","DOCUMENT","COURTYARD"}


def _dielectric(header, layer, node):
    """Resolve one scalar Dk/Df pair without mixing measurement frequencies."""
    values = {}
    aliases = {"DIELECTRIC_CONSTANT":"er", "LOSS_TANGENT":"tan_delta"}
    refs = {r.attrib["id"] for parent in (layer,node) for r in parent.findall("SpecRef")}
    for ref in sorted(refs):
        records = [s for s in header.findall("Spec") if s.get("name")==ref]
        if len(records)!=1:
            raise ValueError(f"Missing or duplicate dielectric Spec {ref}")
        for prop in records[0].findall("Dielectric"):
            field = aliases.get(prop.get("type"))
            if not field:
                continue
            for value in prop.findall("Property"):
                if value.get("layerOrGroupRef",layer.get("name")) != layer.get("name"):
                    continue
                unit = value.get("unit")
                if unit is not None and not (unit=="PERCENT" and field=="tan_delta"):
                    raise ValueError(f"Unsupported {field} unit on {ref}")
                number = _number(value.attrib["value"])/(100 if unit=="PERCENT" else 1)
                hz = None
                if any(k in value.attrib for k in ("refValue","refUnit","refText")):
                    if value.get("refUnit")!="Hz" or "refText" in value.attrib:
                        raise ValueError(f"Use numeric Hz references on {ref}")
                    hz = _positive(_number(value.attrib["refValue"]),"reference_hz")
                if field in values and values[field] != (number,hz):
                    raise ValueError(f"Ambiguous {field} on {layer.get('name')}. Supply a dielectric override.")
                values[field] = (number,hz)
    if not values:
        return None
    if len(values)!=2 or values["er"][1] != values["tan_delta"][1]:
        raise ValueError("Supply matched dielectric constant and loss tangent at one frequency")
    return dict(er=values["er"][0],tan_delta=values["tan_delta"][0],reference_hz=values["er"][1])


def _curve(start,end,center,clockwise,tolerance=.001):
    """Sample a circular contour in source units (mm), excluding its start."""
    c=complex(*center)
    u,v=complex(*start)-c,complex(*end)-c
    radius=abs(u)
    if radius<=GRID or not math.isclose(radius,abs(v),abs_tol=GRID):
        raise ValueError("Invalid contour arc radii")
    sign=-1 if clockwise else 1
    sweep=((sign*math.atan2((v/u).imag,(v/u).real))%math.tau) or math.tau
    count=max(2,math.ceil(sweep/min(math.pi/4,math.sqrt(8*tolerance/radius))))
    if count>100000:
        raise ValueError("Contour arc too large")
    angles=sign*sweep*np.arange(1,count)/count
    points=c+u*np.exp(1j*angles)
    return list(zip(points.real.tolist(),points.imag.tolist()))+[end]


def _stack(data,spec,scale,header):
    layers={}
    negative=spec.get("negative_planes",{})
    if not isinstance(negative,dict) or any(not isinstance(net,str) or not net.strip()
                                            for net in negative.values()):
        raise ValueError("negative_planes must map source layer names to nonblank net names")
    for layer in data.findall("Layer"):
        name=layer.attrib["name"]
        if layer.get("layerFunction")=="DRILL":
            _only(layer,"SpecRef","Span")
        else:
            _only(layer,"SpecRef")
        if name in layers:
            raise ValueError("Expected unique layers")
        if name in negative:
            if layer.get("polarity")!="NEGATIVE" or layer.get("layerFunction")!="PLANE":
                raise ValueError("negative_planes requires a NEGATIVE PLANE layer")
        elif layer.get("polarity")!="POSITIVE":
            raise ValueError("Expected positive layer or explicit negative_planes mapping")
        layers[name]=layer
    if set(negative)-set(layers):
        raise ValueError("Unknown layer in negative_planes")
    stack=_one(data,"Stackup")
    group=_one(stack,"StackupGroup")
    _only(group,"StackupLayer","SpecRef")
    seq=group.findall("StackupLayer")
    if len(seq)<3 or len(seq)%2==0 or len(seq)>63:
        raise ValueError("Use a flat stack with alternating copper and dielectric")
    names=[node.attrib["layerOrGroupRef"] for node in seq]
    if set(names)!={n for n,v in layers.items() if v.get("layerFunction") not in _AUX|{"DRILL"}} or len(set(names))!=len(names):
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
        er=loss=frequency=origin=None
        if i%2:
            if kind not in ("DIELCORE","DIELPREG","DIELBASE"):
                raise ValueError("Expected dielectric ply")
            target=f"dielectric {1+i//2}"
            typ="prepreg" if kind=="DIELPREG" else "core"
            values=materials[name] if name in materials else _dielectric(header,layer,node)
            if values is not None:
                origin="study" if name in materials else "SpecRef"
                er=_positive(values["er"],"er")
                loss=_number(values["tan_delta"])
                frequency=values.get("reference_hz")
                if er<1 or not 0<=loss<=1:
                    raise ValueError("Invalid dielectric values")
                extra=f" (epsilon_r {er}) (loss_tangent {loss})"
                if frequency is not None:
                    frequency=_positive(frequency,"reference_hz")
                    extra+=f" (spec_frequency {frequency})"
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
        rows.append(dict(source=name,layer=target,kind=typ,thickness_mm=thickness,er=er,tan_delta=loss,reference_hz=frequency,material_source=origin))
    height=sum(r["thickness_mm"] for r in rows)
    for parent,key in [(stack,"overallThickness"),(group,"thickness")]:
        if not math.isclose(_number(parent.attrib[key])*scale,height,abs_tol=GRID):
            raise ValueError("Declared stack thickness differs from layer sum")
    header=['(kicad_pcb (version 20240108) (generator "OpenEMLab")',f'(general (thickness {height}))',
            '(layers '+" ".join(declarations)+' (44 "Edge.Cuts" user))',
            '(setup (stackup '+" ".join(stacklines)+'))','(net 0 "")']
    return rows,mapping,header


def _convert(spec,*,artwork=None):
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
    _only(step,"Component","Package","PadStackDef","PhyNetGroup","Datum","Profile","LayerFeature","LogicalNet","NonstandardAttribute")
    if step.get("type","BOARD")!="BOARD" or step.get("stackupRef") not in (None,_one(data,"Stackup").get("name")):
        raise ValueError("Expected a single board and matching stack")
    rows,layers,output=_stack(data,spec,scale,_one(ecad,"CadHeader"))
    def xy(node,keys=("x","y"),offset=(0.,0.)):
        x,y=[_number(node.attrib[key])*scale for key in keys]
        return x+offset[0],-y+offset[1]
    if xy(_one(step,"Datum"))!=(0.,0.):
        raise ValueError("Only zero datum is supported")
    def contour(node,offset):
        _only(node,"Polygon","Cutout")
        def ring(poly):
            _only(poly,"PolyBegin","PolyStepSegment","PolyStepCurve","FillDesc")
            if any(v.get("fillProperty")!="FILL" for v in poly.findall("FillDesc")):
                raise ValueError("Only solid fills are supported")
            begin=_one(poly,"PolyBegin")
            if poly[0] is not begin:
                raise ValueError("Expected PolyBegin first")
            coords=[xy(begin,offset=offset)]
            for p in poly[1:]:
                if p.tag=="PolyStepSegment":
                    coords.append(xy(p,offset=offset))
                elif p.tag=="PolyStepCurve":
                    cw={"true":True,"1":True,"false":False,"0":False}[p.attrib["clockwise"]]
                    coords.extend(_curve(coords[-1],xy(p,offset=offset),
                                         xy(p,("centerX","centerY"),offset),not cw))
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
    copper=list(layers.values())
    ignored=[v.attrib["name"] for v in data.findall("Layer") if v.get("layerFunction") in _AUX]
    drills={}
    for node in data.findall("Layer"):
        if node.get("layerFunction")=="DRILL":
            span=_one(node,"Span")
            a,b=sorted(copper.index(layers[span.attrib[key]]) for key in ("fromLayer","toLayer"))
            if a==b:
                raise ValueError("Empty drill span")
            drills[node.attrib["name"]]=copper[a:b+1]

    def unique(parent,tag,key):
        result={}
        for element in parent.findall(tag):
            name=element.get(key)
            if not name or name in result:
                raise ValueError(f"Missing or duplicate {tag} {key}")
            result[name]=element
        return result

    def rotation(parent):
        if parent.find("Xform") is None:
            return 0.
        transform=_one(parent,"Xform")
        if (_number(transform.get("scale",1))!=1 or any(_number(transform.get(k,0)) for k in ("xOffset","yOffset"))
                or transform.get("mirror","false") not in ("false","0") or transform.get("faceUp","false") not in ("false","0")):
            raise ValueError("Only rotation Xform supported")
        return _number(transform.get("rotation",0))%360

    components={}
    packages=unique(step,"Package","name")
    for ref,node in unique(step,"Component","refDes").items():
        _only(node,"Location","Xform","SpecRef","NonstandardAttribute")
        if node.get("packageRef") and node.get("packageRef") not in packages:
            raise ValueError("Unknown package reference")
        components[ref]=dict(layer=layers[node.attrib["layerRef"]],part=node.get("part"),
                             xy_mm=xy(_one(node,"Location")),rotation_deg=rotation(node))
    logical={}
    for node in step.findall("LogicalNet"):
        for link in node.findall("PinRef"):
            key=link.get("componentRef"),link.attrib["pin"]
            if logical.setdefault(key,node.attrib["name"])!=node.attrib["name"]:
                raise ValueError("Conflicting logical pin nets")
    stacks=unique(step,"PadStackDef","name")
    definitions={}
    for name,stack in stacks.items():
        by_layer=defaultdict(dict)
        for land in stack.findall("PadstackPadDef"):
            source=land.attrib["layerRef"]
            use=land.get("padUse")
            if use in by_layer[source]:
                raise ValueError(f"Duplicate {use} padstack definition on {source}")
            by_layer[source][use]=land
        definitions[name]=by_layer
    dictionary={}
    for table in root.findall("Content/DictionaryStandard"):
        for key,entry in unique(table,"EntryStandard","id").items():
            if key in dictionary or len(entry)!=1:
                raise ValueError("Ambiguous standard primitive")
            dictionary[key]=entry[0],_scale(table)

    def shape(node):
        items=[v for v in node if v.tag not in ("Location","Xform","PinRef")]
        if len(items)!=1:
            raise ValueError("Expected one Pad primitive")
        primitive,factor=items[0],scale
        if primitive.tag=="StandardPrimitiveRef":
            primitive,factor=dictionary[primitive.attrib["id"]]
        _only(primitive,"FillDesc")
        if any(f.get("fillProperty")!="FILL" for f in primitive):
            raise ValueError("Expected solid Pad")
        def dimension(key):
            return _positive(_number(primitive.attrib[key])*factor,"Pad dimension")
        if primitive.tag=="Circle":
            d=dimension("diameter")
            return "circle",d,d
        if primitive.tag=="RectCenter":
            return "rect",dimension("width"),dimension("height")
        raise ValueError(f"Unsupported Pad shape {primitive.tag}")

    pours=[]
    negative=spec.get("negative_planes",{})
    exclusions=defaultdict(list)
    flash_count=defaultdict(int)
    stroke_count=defaultdict(int)
    pads=defaultdict(dict)
    holes={}
    stacks_at=defaultdict(list)
    for block in step.findall("LayerFeature"):
        source_layer=block.get("layerRef")
        if source_layer in ignored:
            continue
        layer=layers.get(source_layer)
        if not layer and source_layer not in drills:
            raise ValueError("Feature on non-copper or unknown layer")
        _only(block,"Set")
        for group in block:
            net=group.get("net","")
            if group.get("polarity","POSITIVE")!="POSITIVE":
                raise ValueError("Each set needs positive polarity")
            if source_layer in negative:
                _only(group,"Features","NonstandardAttribute","SpecRef")
                if group.get("componentRef") or group.get("padUsage") or net not in ("",negative[source_layer]):
                    raise ValueError("Negative plane requires a single unambiguous net without pad metadata")
                net=negative[source_layer]
            if source_layer in drills:
                _only(group,"Hole","NonstandardAttribute","SpecRef")
                for hole in group.findall("Hole"):
                    _only(hole,"SpecRef")
                    center=xy(hole)
                    span=drills[source_layer]
                    status=hole.get("platingStatus")
                    d=_positive(_number(hole.attrib["diameter"])*scale,"hole diameter")
                    if hole.get("type","CIRCLE")!="CIRCLE" or status not in ("VIA","PLATED","NONPLATED"):
                        raise ValueError("Duplicate or unsupported circular drill")
                    if status=="NONPLATED" and (net or span!=copper):
                        raise ValueError("Nonplated drill must be unnetted and through")
                    bore=sh.Point(center).buffer(d/2)
                    if not profile.contains(bore):
                        raise ValueError("Drill outside profile")
                    if center in holes:
                        if not stacks_at[center]:
                            stacks_at[center].append(holes[center])
                        stacks_at[center].append((status,net,d,span,bore))
                    else:
                        holes[center]=(status,net,d,span,bore)
                continue
            _only(group,"Features","Pad","NonstandardAttribute","SpecRef")
            if not net.strip():
                raise ValueError("Each set needs a named positive board net")
            if not group.findall("Features") and not group.findall("Pad"):
                raise ValueError("Empty feature set")
            quoted=json.dumps(net,ensure_ascii=False)
            if net not in nets:
                nets[net]=len(nets)+1
                output.append(f'(net {nets[net]} {quoted})')
            for pad in group.findall("Pad"):
                kind,w,h=shape(pad)
                center=xy(_one(pad,"Location"))
                angle=rotation(pad)
                if layer in pads[center]:
                    raise ValueError("Duplicate Pad center on layer")
                stack=pad.get("padstackDefRef")
                if stack:
                    defs=definitions[stack]
                    uses=defs.get(source_layer,{})
                    land=uses.get("REGULAR")
                    if (land is None or set(uses)-{"REGULAR","ANTIPAD"} or shape(land)!=(kind,w,h)
                            or xy(_one(land,"Location"))!=(0.,0.) or rotation(land)):
                        raise ValueError("Pad disagrees with regular padstack")
                pin=pad.find("PinRef")
                ref=group.get("componentRef")
                key=None
                if pin is not None:
                    pin=_one(pad,"PinRef")
                    ref=pin.get("componentRef",ref)
                    if ref not in components or group.get("componentRef",ref)!=ref or not pin.get("pin"):
                        raise ValueError("Missing or conflicting Pad component")
                    key=ref,pin.attrib["pin"]
                    if logical.get(key,net)!=net:
                        raise ValueError("Logical and physical pin nets disagree")
                elif ref:
                    raise ValueError("Component Pad requires PinRef")
                geom=sh.Point(center).buffer(w/2) if kind=="circle" else affinity.translate(
                    affinity.rotate(sh.box(-w/2,-h/2,w/2,h/2),-angle),*center)
                if not profile.covers(geom):
                    raise ValueError("Pad outside profile")
                regions[net,layer].append(geom)
                pads[center][layer]=(net,key,kind,w,h,angle,stack,group.get("padUsage"))
            for feature in group.findall("Features"):
                primitives=("Circle","RectCenter","StandardPrimitiveRef")
                if any(v.tag in primitives for v in feature):
                    _only(feature,"Xform","Location",*primitives)
                    kind,w,h=shape(feature)
                    angle=rotation(feature)
                    base=(sh.Point(0,0).buffer(w/2) if kind=="circle" else
                          affinity.rotate(sh.box(-w/2,-h/2,w/2,h/2),-angle))
                    locations=feature.findall("Location")
                    if not locations:
                        raise ValueError("Provide explicit flash locations.")
                    for pos in locations:
                        geom=affinity.translate(base,*xy(pos))
                        if not profile.covers(geom):
                            raise ValueError("Flash outside board profile")
                        if source_layer in negative:
                            exclusions[source_layer].append(geom)
                            flash_count[source_layer]+=1
                        else:
                            pours.append((net,layer,geom))
                    continue
                _only(feature,"Location","Contour","Line","Arc")
                location=xy(_one(feature,"Location")) if feature.find("Location") is not None else (0.,0.)
                items=[v for v in feature if v.tag!="Location"]
                if len(items)!=1:
                    raise ValueError("Expected one geometry per Features")
                obj=items[0]
                if obj.tag in ("Line","Arc"):
                    if len(obj)!=1 or obj[0].tag not in ("LineDesc","LineDescRef"):
                        raise ValueError("Expected one line description")
                    w=(linewidth(obj[0],scale) if obj[0].tag=="LineDesc" else widths[obj[0].attrib["id"]])
                    a,b=[xy(obj,(key+"X",key+"Y"),location) for key in ("start","end")]
                    if a==b:
                        raise ValueError("Degenerate line")
                    if obj.tag=="Arc":
                        center=complex(*xy(obj,("centerX","centerY"),location))
                        u,v=complex(*a)-center,complex(*b)-center
                        if not abs(u) or not math.isclose(abs(u),abs(v),abs_tol=GRID):
                            raise ValueError("Invalid arc radii")
                        # Reversing Y reverses angular travel.
                        sign={"true":1,"1":1,"false":-1,"0":-1}[obj.attrib["clockwise"]]
                        theta=sign*((sign*math.atan2((v/u).imag,(v/u).real))%math.tau)
                        mid=center+u*complex(math.cos(theta/2),math.sin(theta/2))
                        row=["arc",["start",*a],["mid",mid.real,mid.imag],["end",*b]]
                        geom=_arc_track(row,min(.001,w/20)).buffer(w/2)
                        path=f"arc (start {a[0]} {a[1]}) (mid {mid.real} {mid.imag}) (end {b[0]} {b[1]})"
                    else:
                        geom=sh.LineString([a,b]).buffer(w/2)
                        path=f"segment (start {a[0]} {a[1]}) (end {b[0]} {b[1]})"
                    if source_layer in negative:
                        if not profile.covers(geom):
                            raise ValueError("Exclusion stroke outside board profile")
                        exclusions[source_layer].append(geom)
                        stroke_count[source_layer]+=1
                        continue
                    output.append(f'({path} (width {w}) (layer "{layer}") (net {nets[net]}))')
                else:
                    geom=contour(obj,location)
                    if not profile.covers(geom):
                        raise ValueError("Copper outside board profile")
                    if source_layer in negative:
                        exclusions[source_layer].append(geom)
                    else:
                        pours.append((net,layer,geom))
                    continue
                if not profile.covers(geom):
                    raise ValueError("Copper outside board profile")
                regions[net,layer].append(geom)
    planes=[]
    for source,net in negative.items():
        if not exclusions[source]:
            raise ValueError("Negative plane requires explicit exclusion artwork")
        # Invert once per layer, after combining all blocks. Overlapping
        # clearances must never toggle copper back on.
        mask=sh.union_all(exclusions[source])
        plane=profile.difference(mask)
        if plane.is_empty or not plane.is_valid or plane.geom_type not in ("Polygon","MultiPolygon"):
            raise ValueError("No valid copper remains on negative plane")
        layer=layers[source]
        planes.append(dict(source=source,layer=layer,net=net,
                           contours=len(exclusions[source])-flash_count[source]-stroke_count[source],
                           flashes=flash_count[source],strokes=stroke_count[source],
                           profile_mm2=profile.area,excluded_mm2=mask.area,
                           before_drilling_mm2=plane.area))
        pours.append((net,layer,plane))
    if not regions and not pours:
        raise ValueError("No copper features")
    footprints=defaultdict(list)
    placed=set()
    contacts={}
    bores=defaultdict(list)
    clearances=defaultdict(list)
    removed=[]
    counts=dict(via_count=0,nonplated_count=0,through_pad_count=0,smd_count=0)
    # A VIA with a surface PinRef is both a barrel and a named terminal.
    # Preserve the contact as a separate footprint on the same circular land.
    via_pins=[]
    for center,(status,_,_,_,_) in holes.items():
        if status!="VIA":
            continue
        for layer,land in list(pads.get(center,{}).items()):
            net,key,kind,w,h,angle,stack,usage=land
            if not key:
                continue
            ref,pin=key
            name=f"{ref}.{pin}"
            if (layer not in (copper[0],copper[-1]) or components[ref]["layer"]!=layer
                    or name in contacts or kind!="circle"):
                raise ValueError("Via-in-pad requires a unique circular outer contact on its component layer.")
            x,y=center
            cx,cy=components[ref]["xy_mm"]
            footprints[ref].append(f'(pad {json.dumps(pin,ensure_ascii=False)} smd circle (at {x-cx} {y-cy}) '
                                   f'(size {w} {h}) (layers "{layer}") (net {nets[net]} {json.dumps(net,ensure_ascii=False)}))')
            contacts[name]=dict(net=net,layers=[layer],xy_mm=center)
            placed.add(key)
            via_pins.append(name)
            pads[center][layer]=(net,None,kind,w,h,angle,stack,"VIA")
    # Adjacent blind drills may share a landing. Keep both barrel IDs,
    # but subtract the shared bore once. Reject ambiguous spans and nets.
    for center,chain in stacks_at.items():
        chain.sort(key=lambda h:copper.index(h[3][0]))
        lands=pads.get(center,{})
        owners={v[0] for v in lands.values()}|{h[1] for h in chain if h[1]}
        span=[chain[0][3][0],*(h[3][-1] for h in chain)]
        if (len(owners)!=1 or set(lands)!=set(span) or len({h[2] for h in chain})!=1
                or any(h[0]!="VIA" or h[3]!=span[i:i+2] for i,h in enumerate(chain))
                or any(v[1] or v[2]!="circle" or v[6] or v[3]<=chain[0][2] for v in lands.values())):
            raise ValueError("Duplicate or unsupported stacked drill. Require adjacent same-bore vias and explicit circular lands.")
        for layer in span:
            bores[layer].append(chain[0][4])
        x,y=center
        for _,_,d,(a,b),_ in chain:
            w=lands[a][3]
            sizes=f'(layer "{a}" (size {w})) (layer "{b}" (size {lands[b][3]}))'
            output.append(f'(via (at {x} {y}) (size {w}) (drill {d}) (layers "{a}" "{b}") '
                          f'(padstack (mode custom) {sizes}) (net {nets[lands[a][0]]}))')
            counts["via_count"]+=1
        del holes[center],pads[center]
    for center,(status,net,d,span,bore) in holes.items():
        for layer in span:
            bores[layer].append(bore)
        if status=="NONPLATED":
            if center in pads:
                raise ValueError("Nonplated hole through Pad")
            counts["nonplated_count"]+=1
            x,y=center
            output.append(f'(footprint "NPTH" (layer "F.Cu") (at {x} {y}) '
                          f'(pad "" np_thru_hole circle (at 0 0) (size {d} {d}) (drill {d}) (layers "*.Cu")))')
        else:
            lands=pads.get(center,{})
            missing=set(span)-set(lands)
            refs={v[6] for v in lands.values()}
            if (not set(lands)<=set(span) or len(refs)!=1 or
                    (missing and (not missing<=set(span[1:-1]) or None in refs
                                  or any(v[1] is not None for v in lands.values())))):
                raise ValueError("Plated hole requires explicit Pad or internal via antipad within drill span")
            stack=next(iter(refs))
            if stack is None:
                continue
            defs=definitions[stack]
            for source,uses in defs.items():
                if "ANTIPAD" in uses and layers.get(source) not in span[1:-1]:
                    raise ValueError("ANTIPAD requires an internal layer of the drill span")
            for layer in span[1:-1]:
                source=next(k for k,v in layers.items() if v==layer)
                uses=defs.get(source,{})
                anti=uses.get("ANTIPAD")
                if layer in missing and set(uses)!={"ANTIPAD"}:
                    raise ValueError("Missing Pad requires only an explicit ANTIPAD on drill span")
                if anti is None:
                    continue
                # A retained via land connects to its own pour. An antipad-only
                # definition omits the land and clears all pours at this barrel.
                owner=None
                land_diameter=0.
                if layer in lands:
                    owner,pin,kind,land_diameter,*_=lands[layer]
                    if pin is not None or kind!="circle":
                        raise ValueError("Combined ANTIPAD requires circular unpinned via artwork")
                kind,width,height=shape(anti)
                if (min(width,height)<=max(d,land_diameter)+2*GRID or rotation(anti)
                        or xy(_one(anti,"Location"))!=(0.,0.)):
                    raise ValueError("Expected centered ANTIPAD larger than bore and land")
                x,y=center
                mask=(sh.Point(center).buffer(width/2,quad_segs=64) if kind=="circle" else
                      sh.box(x-width/2,y-height/2,x+width/2,y+height/2))
                clearances[layer].append((owner,mask))
                record=dict(layer=layer,xy_mm=list(center),shape=kind,land_net=owner,
                            land_diameter_mm=land_diameter,width_mm=width,height_mm=height)
                if kind=="circle":
                    record["diameter_mm"]=width
                removed.append(record)
    indices={layer:sh.STRtree([g for _,g in rows]) for layer,rows in clearances.items()}
    def masks(net,layer,geom):
        if layer not in indices:
            return []
        rows=clearances[layer]
        return [rows[i][1] for i in indices[layer].query(geom,predicate="intersects") if rows[i][0]!=net]

    for (net,layer),items in regions.items():
        if any(masks(net,layer,g) for g in items):
            raise ValueError("Antipad intersects explicit pad or trace")
    for net,layer,polygon in pours:
        quoted=json.dumps(net,ensure_ascii=False)
        openings=masks(net,layer,polygon)
        if openings:
            polygon=polygon.difference(sh.union_all(openings))
        if polygon.is_empty:
            raise ValueError("Antipads consume entire pour")
        for geom in sh.get_parts(polygon):
            regions[net,layer].append(geom)
            # Triangles preserve holes in the filled-polygon representation.
            patches=sh.get_parts(sh.constrained_delaunay_triangles(geom)) if geom.interiors else [geom]
            for patch in patches:
                points=" ".join(f"(xy {x} {y})" for x,y in patch.exterior.coords[:-1])
                output.append(f'(zone (net {nets[net]}) (net_name {quoted}) (layer "{layer}") (hatch edge 0.5) '
                              f'(polygon (pts {points})) (filled_polygon (layer "{layer}") (pts {points})))')
    hits=[]
    if artwork is not None:
        from .excellon import reconstruct
        hits=reconstruct(artwork,layers,nets,output,regions,bores,counts,profile)
    for layer,items in bores.items():
        if len(sh.get_parts(sh.union_all(items)))!=len(items):
            raise ValueError("Overlapping drills")
    for center,lands in pads.items():
        x,y=center
        hole=holes.get(center)
        via_stack=""
        if hole and (len(set(lands.values()))!=1 or set(lands)!=set(hole[3])):
            attrs={(v[0],v[1],v[2],v[6]) for v in lands.values()}
            if len(attrs)!=1 or any(v[1] is not None or v[2]!="circle" or v[7]=="TERMINATION" for v in lands.values()):
                raise ValueError("Nonuniform plated Pad stack requires circular via lands on one net")
            if any(v[3]<=hole[2] for v in lands.values()):
                raise ValueError("Drill violates annulus")
            sizes=" ".join(f'(layer "{layer}" (size {v[3]}))' for layer,v in lands.items())
            sizes+="".join(f' (layer "{layer}" (size 0))' for layer in hole[3] if layer not in lands)
            via_stack=f" (padstack (mode custom) {sizes})"
        for layer,(net,key,kind,w,h,angle,stack,usage) in lands.items():
            if stack:
                defs=stacks[stack]
                if not hole and any("ANTIPAD" in uses for uses in definitions[stack].values()):
                    raise ValueError("ANTIPAD requires a matching hole")
                if defs.find("PadstackHoleDef") is not None:
                    definition=_one(defs,"PadstackHoleDef")
                    if (not hole or xy(definition)!=(0.,0.) or definition.get("platingStatus")!=hole[0]
                            or not math.isclose(scale*_number(definition.attrib["diameter"]),hole[2],abs_tol=GRID)):
                        raise ValueError("Drill disagrees with padstack")
            if hole:
                status,drill_net,d,span,_=hole
                if d>=min(w,h) or (drill_net and drill_net!=net):
                    raise ValueError("Drill violates annulus or net")
                if key is None:
                    if kind!="circle" or usage=="TERMINATION":
                        raise ValueError("Expected circular via lands or named through pin")
                    counts["via_count"]+=1
                    output.append(f'(via (at {x} {y}) (size {w}) (drill {d}) (layers "{span[0]}" "{span[-1]}"){via_stack} (net {nets[net]}))')
                    break
                if status!="PLATED" or span!=copper or usage=="VIA":
                    raise ValueError("Through pin requires plated through drill")
                counts["through_pad_count"]+=1
                typ,drill,target="thru_hole",f"(drill {d})","*.Cu"
            else:
                if usage=="VIA" or key is None:
                    raise ValueError("Expected Pad with PinRef or matching via drill")
                if components[key[0]]["layer"]!=layer:
                    raise ValueError("Component and Pad layers disagree")
                counts["smd_count"]+=1
                typ,drill,target="smd","",layer
            ref,pin=key
            name=f"{ref}.{pin}"
            if name in contacts:
                raise ValueError("Duplicate component pin")
            placed.add(key)
            contacts[name]=dict(net=net,layers=span if hole else [layer],xy_mm=center)
            cx,cy=components[ref]["xy_mm"]
            footprints[ref].append(f'(pad {json.dumps(pin,ensure_ascii=False)} {typ} {kind} (at {x-cx} {y-cy} {angle}) '
                                   f'(size {w} {h}) {drill} (layers "{target}") (net {nets[net]} {json.dumps(net,ensure_ascii=False)}))')
            if hole:
                break
    if any(key not in placed for key in logical if key[0]):
        raise ValueError("Logical component pin has no physical Pad")
    for ref,items in footprints.items():
        component=components[ref]
        x,y=component["xy_mm"]
        output.append(f'(footprint "IPC" (layer "{component["layer"]}") (at {x} {y}) '
                      f'(property "Reference" {json.dumps(ref,ensure_ascii=False)}) '+" ".join(items)+")")
    cut={layer:sh.union_all(items) for layer,items in bores.items()}
    for key,items in regions.items():
        if key[1] in cut:
            regions[key]=[sh.union_all(items).difference(cut[key[1]])]
    inventory=dict(via_in_pad=via_pins,negative_planes=planes,antipads=removed,ignored_layers=ignored,components=components,pins=contacts,component_count=len(components),**counts)
    if artwork is not None:
        inventory["drill_hits"]=hits
    return "\n".join(output+[')','']),rows,regions,inventory


def solve(spec,out=None,*,artwork=None):
    try:
        text,rows,regions,inventory=_convert(spec,artwork=artwork)
    except KeyError as exc:
        raise ValueError(f"Missing value or unknown reference {exc}") from exc
    with TemporaryDirectory() as tmp:
        path=Path(tmp)/"converted.kicad_pcb"
        path.write_text(text,encoding="utf8")
        board=Board(dict(board=path)).build({net for net,_ in regions})
        if (len(board.barrels)!=inventory["via_count"]+inventory["through_pad_count"]
                or set(board.pads)!=set(inventory["pins"])
                or any(board.pad_net(k)!=v["net"] for k,v in inventory["pins"].items())):
            raise ValueError("Pin or barrel mismatch")
        if set(board.copper)!=set(regions):
            raise ValueError("Net or layer mismatch")
    inventory["vias"]=[]
    at_land=defaultdict(list)
    for via in board.barrels:
        for layer in via.land_layers:
            at_land[via.center,layer].append(via.name)
    for via in board.barrels:
        ends=[via.layers[0],via.layers[-1]]
        faces=sum(k in (board.layers[0],board.layers[-1]) for k in ends)
        neighbors={name for l in via.land_layers for name in at_land[via.center,l]}-{via.name}
        inventory["vias"].append(dict(name=via.name,net=via.net,xy_mm=list(via.center),
            layers=via.layers,span_type=("buried","blind","through")[faces],
            drill_mm=via.drill,pad_diameters_mm=via.pad_diameters_mm,land_layers=via.land_layers,
            omitted_lands=[l for l in via.layers if l not in via.land_layers],stacked_with=sorted(neighbors)))
    records=[]
    for (net,layer),shapes in regions.items():
        source=sh.union_all(shapes)
        imported=board.copper[net,layer]
        error=source.symmetric_difference(imported).area
        if error>max(source.area*1e-5,source.length*GRID) or len(sh.get_parts(source))!=len(sh.get_parts(imported)):
            raise ValueError("Geometry changed during conversion")
        parts=sh.get_parts(imported)
        voids=[ring for part in parts for ring in part.interiors]
        if len(voids)!=sum(len(part.interiors) for part in sh.get_parts(source)):
            raise ValueError("Void count changed during conversion")
        records.append(dict(net=net,layer=layer,area_mm2=imported.area,area_error_mm2=error,
                            islands=len(parts),voids=len(voids),
                            enclosed_void_mm2=sum(sh.Polygon(ring).area for ring in voids)))
    result=dict(net_count=len({net for net,_ in regions}),layer_count=(len(rows)+1)//2,
                copper_area_mm2=sum(v["area_mm2"] for v in records),
                max_area_error_mm2=max(v["area_error_mm2"] for v in records),stackup=rows,copper=records,
                **inventory,warnings=["Simulation geometry only. Y is reversed. Verify dielectric source and measurement frequency in the stackup. Package bodies and manufacturing details excluded."])
    if inventory["via_in_pad"]:
        result["warnings"].append("Via-in-pad contact detected. Specify actual fill and cap layers in via_models for the full-wave solve.")
    if inventory["negative_planes"]:
        result["warnings"].append("Negative planes use the closed profile minus exclusion artwork. Verify net assignments and edge clearances.")
    if inventory["ignored_layers"]:
        result["warnings"].append("Excluded non-stack artwork layers: "+", ".join(inventory["ignored_layers"]))
    if out is not None:
        out=Path(out)
        out.mkdir(exist_ok=True,parents=True)
        from .connectivity import export
        graph=export(board,out)
        via_report=dict(vias=inventory["vias"],via_in_pad=inventory["via_in_pad"],
                        nonplated_count=inventory["nonplated_count"],drill_hits=inventory.get("drill_hits",[]),
                        layer_map={r["source"]:r["layer"] for r in rows if r["kind"]=="copper"},
                        coordinates="Imported mm, source Y reversed. Before solver overrides.")
        (out/"via_inventory.json").write_text(json.dumps(via_report,indent=2,allow_nan=False),encoding="utf8")
        result.update(split_nets=graph["split_nets"],unresolved=graph["unresolved"])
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
<h1>Board copper import</h1><p>Inspect every net and layer before solving. Area errors measure the symmetric difference after reimport.</p>
<pre>'''+escape(json.dumps(result,indent=2))+'</pre></html>',encoding="utf8")
    return result
