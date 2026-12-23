"""Strict Gerber X2 copper import through the checked IPC adapter."""
from collections import defaultdict
from pathlib import Path
import re
from tempfile import TemporaryDirectory
import xml.etree.ElementTree as ET
import shapely as sh
from . import ipc, odb, report
from .dc import _positive


def _read(path, layer, total, *, source=None, flashes=None, tracks=None):
    raw = Path(path).read_text(encoding="utf-8-sig")
    if len(raw)>16000000:
        raise ValueError("Reduce Gerber file size")
    features = defaultdict(list)
    aps = {}
    tool = net = pos = region = scale = units = None
    dark = True
    checked = ended = False
    for chunk in raw.split("*"):
        token = chunk.strip("% \t\r\n")
        if not token:
            continue
        if ended:
            raise ValueError("Unexpected data after Gerber end")
        if token.startswith("G04 #@! "):
            token=token[8:].strip()
        elif token.startswith("G04"):
            continue
        if token.startswith("TF.FileFunction,"):
            side = "Top" if layer==1 else "Bot" if layer==total else "Inr"
            if checked or token.split(",")[1:4]!=["Copper",f"L{layer}",side]:
                raise ValueError("Gerber copper order differs from stack")
            checked = True
        elif token.startswith("TF.FilePolarity,"):
            if token!="TF.FilePolarity,Positive":
                raise ValueError("Only positive Gerber files supported")
        elif token.startswith(("TF.","TA.","TO.P,","TO.C,")):
            continue
        elif token.startswith("TO.N,"):
            net = token[5:]
            if not net or "," in net or net=="N/C" or chr(92) in net:
                raise ValueError("Expected one named net per Gerber object")
        elif token in ("TD","TD.N"):
            net = None
        elif token.startswith("TD."):
            continue
        elif token in ("MOMM","MOIN") and units is None:
            units = 1. if token=="MOMM" else 25.4
        elif (m:=re.fullmatch(r"FSLAX([1-6])([1-6])Y\1\2",token)) and scale is None:
            digits = sum(map(int,m.groups()))
            scale = 10.**-int(m[2])
        elif (m:=re.fullmatch(r"ADD([1-9]\d+)([CR]),([0-9.]+)(?:X([0-9.]+))?",token)):
            if not units or m[1] in aps or (m[2]=="R")!=bool(m[4]):
                raise ValueError("Invalid aperture or unsupported hole")
            w = units*_positive(float(m[3]),"aperture")
            h = units*_positive(float(m[4]),"aperture") if m[4] else None
            aps[m[1]] = w,h
        elif token in ("LPD","LPC") and region is None:
            dark = token=="LPD"
        elif token=="G36" and region is None:
            region = []
        elif token=="G37" and region is not None:
            if len(region)<4 or region[0]!=region[-1]:
                raise ValueError("Gerber region requires one closed contour")
            poly = sh.Polygon(region)
            if not poly.is_valid or not poly.area:
                raise ValueError("Invalid Gerber region")
            region = None
            _paint(features,poly,net,dark)
        elif token=="G01":
            continue
        elif token=="M02":
            ended = True
        elif (m:=re.fullmatch(r"D([1-9]\d+)",token)) and m[1] in aps:
            tool = aps[m[1]]
        elif (m:=re.fullmatch(r"(?:G01)?(?:X([+-]?\d+))?(?:Y([+-]?\d+))?D0?([123])",token)):
            if not units or not scale or any(v and len(v.lstrip("+-"))>digits for v in m.groups()[:2]):
                raise ValueError("Missing or inconsistent Gerber coordinate format")
            if pos is None and None in m.groups()[:2]:
                raise ValueError("First Gerber coordinate requires both axes.")
            point = tuple(int(v)*scale*units if v else pos[i] for i,v in enumerate(m.groups()[:2]))
            op = m[3]
            if region is not None:
                if op!=("1" if region else "2"):
                    raise ValueError("Expected a single linear Gerber region")
                region.append(point)
            elif op!="2":
                if tool is None:
                    raise ValueError("Select aperture first")
                w,h = tool
                x,y = point
                if op=="3":
                    if flashes is not None and dark and not h:
                        flashes[source,round(x,6),round(y,6)].add((net,w))
                    geom = sh.box(x-w/2,y-h/2,x+w/2,y+h/2) if h else sh.Point(point).buffer(w/2,quad_segs=64)
                else:
                    if pos is None or h or pos==point:
                        raise ValueError("Use distinct endpoints and circular stroke aperture")
                    if tracks is not None and dark:
                        tracks.append((source,net,pos,point,w))
                    geom = sh.LineString([pos,point]).buffer(w/2,quad_segs=64)
                _paint(features,geom,net,dark)
            pos = point
        else:
            raise ValueError(f"Unsupported Gerber command {token[:48]}")
    if region is not None or not ended or not checked:
        raise ValueError("Incomplete Gerber file or missing X2 layer metadata")
    shapes = {k:sh.union_all(v) for k,v in features.items() if v}
    if not shapes:
        raise ValueError("No copper on Gerber layer")
    return shapes


def _paint(features,geom,net,dark):
    if dark:
        if not net:
            raise ValueError("Named X2 TO.N required on all dark copper")
        features[net].append(geom)
    else:
        for key in features:
            features[key] = [g.difference(geom) for g in features[key] if not geom.covers(g)]


def solve(spec,out=None):
    layers = spec["stackup"]
    n = (len(layers)+1)//2
    if len(layers)!=2*n-1 or not 2<=n<=32:
        raise ValueError("Alternate copper files and dielectric layers")
    root = ET.Element("IPC-2581",xmlns="http://webstds.ipc.org/2581",revision="C")
    ecad = ET.SubElement(root,"Ecad",name="Gerber")
    ET.SubElement(ecad,"CadHeader",units="MILLIMETER")
    data = ET.SubElement(ecad,"CadData")
    total = str(sum(_positive(v["thickness_mm"],"thickness") for v in layers))
    stack = ET.SubElement(data,"Stackup",name="Stack",overallThickness=total)
    group = ET.SubElement(stack,"StackupGroup",thickness=total)
    step = ET.SubElement(data,"Step",name="Artwork",type="BOARD")
    ET.SubElement(step,"Datum",x="0",y="0")
    x,y,u,v = spec["bounds_mm"]
    if x>=u or y>=v:
        raise ValueError("Provide increasing rectangular bounds")
    odb._rings(ET.SubElement(step,"Profile"),[sh.box(x,y,u,v).exterior.coords])
    materials = {}
    flashes = defaultdict(set)
    tracks = []
    drills = spec.get("drills",[])
    if not isinstance(drills,list) or any(not isinstance(job,dict) for job in drills):
        raise ValueError("Supply drills as a list of Excellon jobs.")
    for i,row in enumerate(layers):
        name = row["name"]
        side = "TOP" if i==0 else "BOTTOM" if i==len(layers)-1 else "INTERNAL"
        ET.SubElement(data,"Layer",name=name,side=side,polarity="POSITIVE",
                      layerFunction="DIELCORE" if i%2 else "CONDUCTOR")
        ET.SubElement(group,"StackupLayer",layerOrGroupRef=name,thickness=str(row["thickness_mm"]))
        if i%2:
            materials[name] = dict(er=row["er"],tan_delta=row["tan_delta"])
            continue
        block = ET.SubElement(step,"LayerFeature",layerRef=name)
        for net,geom in _read(row["file"],i//2+1,n,source=name,flashes=flashes,tracks=tracks).items():
            for poly in sh.get_parts(geom):
                feature = ET.SubElement(ET.SubElement(block,"Set",net=net),"Features")
                odb._rings(ET.SubElement(feature,"Contour"),[poly.exterior.coords,*[r.coords for r in poly.interiors]])
    with TemporaryDirectory() as tmp:
        path = Path(tmp)/"geometry.xml"
        ET.ElementTree(root).write(path,encoding="utf8")
        result = ipc.solve(dict(file=str(path),dielectrics=materials),out,artwork=(drills,flashes,tracks) if drills or spec.get("recover_tracks") else None)
    if drills:
        result["warnings"].append("Check source drill spans, units and plating. Tool diameters are modeled as finished unless finished_mm is supplied. Only intact linear strokes are recovered.")
    else:
        result["warnings"].append("Planar X2 artwork only. No drill connectivity. Board rectangle and materials supplied by user.")
    if out:
        report.render(Path(out)/"report.html","Gerber X2 import",result,[])
    return result
