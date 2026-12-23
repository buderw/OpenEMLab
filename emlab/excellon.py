"""Absolute, round-hit Excellon input and checked X2 land reconstruction."""
from pathlib import Path
import re
import math

import shapely as sh

NUMBER = r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)"


def read(job):
    """Return (tool, x, y, diameter) hits in source millimetres."""
    if set(job)-{"file","layers","plated","digits","suppression","tools"}:
        raise ValueError("Unknown drill-file setting.")
    path = Path(job["file"])
    if path.stat().st_size>16_000_000:
        raise ValueError("Reduce drill file size.")
    units = tool = None
    digits = job.get("digits")
    suppression = job.get("suppression")
    tools = {}
    coords = {}
    hits = []
    header = ended = False

    def coordinate(token):
        if "." in token:
            return float(token)*units
        if (not isinstance(digits,list) or len(digits)!=2 or
                any(type(n)!=int or not 0<=n<=8 for n in digits)):
            raise ValueError("Implicit drill coordinates require digits [integer, fractional].")
        raw = token.lstrip("+-")
        if len(raw)>sum(digits):
            raise ValueError("Drill coordinate exceeds declared precision.")
        if len(raw)<sum(digits):
            if suppression not in ("leading","trailing"):
                raise ValueError("Specify leading or trailing drill zero suppression.")
            if suppression=="trailing":
                raw = raw.ljust(sum(digits),"0")
        return (-1 if token.startswith("-") else 1)*int(raw)*units*10**(-digits[1])

    for line in path.read_text(encoding="utf-8-sig").splitlines():
        if match:=re.fullmatch(r";\s*FILE_FORMAT\s*=\s*(\d):(\d)",line.strip(),re.I):
            fmt=[int(v) for v in match.groups()]
            if digits and digits!=fmt:
                raise ValueError("Conflicting drill digits.")
            digits=fmt
        row = line.partition(";")[0].strip().upper()
        if not row:
            continue
        if ended:
            raise ValueError("Data after drill end.")
        if row=="M48" and not tools and not hits:
            header = True
        elif row in ("%","M95") and header:
            header = False
        elif row in ("G90","G05","FMAT,2","ICI,OFF"):
            continue
        elif m:=re.fullmatch(r"(METRIC|INCH|M71|M72)(?:,(LZ|TZ))?(?:,(0+)\.(0+))?",row):
            if units is not None:
                raise ValueError("Duplicate drill units.")
            units = 1. if m[1] in ("METRIC","M71") else 25.4
            if m[2]:
                # Excellon LZ keeps leading zeroes, TZ keeps trailing zeroes.
                side = "trailing" if m[2]=="LZ" else "leading"
                if suppression and side!=suppression:
                    raise ValueError("Conflicting drill zero suppression.")
                suppression = side
            if m[3]:
                fmt = [len(m[3]),len(m[4])]
                if digits and digits!=fmt:
                    raise ValueError("Conflicting drill digits.")
                digits = fmt
        elif m:=re.fullmatch(r"T(\d+)(?:F\d+)?(?:S\d+)?C("+NUMBER+r")(?:F\d+)?(?:S\d+)?",row):
            key = int(m[1])
            if not units or not key or key in tools or not 0<float(m[2])*units<1000:
                raise ValueError("Invalid drill tool or missing units.")
            tools[key] = float(m[2])*units
        elif m:=re.fullmatch(r"T(\d+)",row):
            tool = int(m[1])
            if header or (tool and tool not in tools):
                raise ValueError("Select a defined drill tool after the header.")
        elif row in ("M30","M00") and not header:
            ended = True
        elif m:=re.fullmatch(r"(?:X("+NUMBER+r"))?(?:Y("+NUMBER+r"))?",row):
            if not tool or header:
                raise ValueError("Select a drill tool before coordinates.")
            for axis,token in zip("xy",m.groups()):
                if token:
                    coords[axis] = coordinate(token)
            if len(coords)!=2 or not all(math.isfinite(v) for v in coords.values()):
                raise ValueError("First drill hit requires finite X and Y.")
            hits.append((str(tool),round(coords["x"],6),round(coords["y"],6),tools[tool]))
        else:
            raise ValueError(f"Unsupported Excellon command {row[:50]}")
    if not hits or not ended:
        raise ValueError("Missing drill hits or program end.")
    if set(job.get("tools",{}))-{t for t,*_ in hits}:
        raise ValueError("Unused drill tool settings.")
    return hits


def reconstruct(artwork,layers,nets,output,regions,bores,counts,profile):
    """Emit checked primitives alongside the authoritative contours."""
    jobs,flashes,tracks = artwork
    copper = {k:sh.union_all(v) for k,v in regions.items()}
    expanded={key:geom.buffer(2e-6) for key,geom in copper.items()}
    for geom in expanded.values():
        sh.prepare(geom)
    for source,net,a,b,width in tracks:
        layer = layers[source]
        x,y = a
        u,v = b
        shape = sh.LineString([(x,-y),(u,-v)]).buffer(width/2)
        if (net,layer) not in copper or not expanded[net,layer].covers(shape):
            # Negative artwork may have cut the original stroke.
            continue
        output.append(f'(segment (start {x} {-y}) (end {u} {-v}) (width {width}) (layer "{layer}") (net {nets[net]}))')
    names = list(layers)
    records = []
    junctions = {}
    for job in jobs:
        pair = job.get("layers")
        if not isinstance(pair,list) or len(pair)!=2 or pair[0]==pair[1]:
            raise ValueError("Specify two distinct source layer names for each drill span.")
        lo,hi = sorted(names.index(k) for k in pair)
        span = names[lo:hi+1]
        for key,x,y,d in read(job):
            tool = job.get("tools",{}).get(key,{})
            if set(tool)-{"plated","net","pad_diameters_mm","finished_mm"}:
                raise ValueError("Unknown drill tool option.")
            plated = tool.get("plated",job.get("plated"))
            if type(plated)!=bool:
                raise ValueError("Explicit plated boolean required per drill file or tool.")
            diameter = tool.get("finished_mm",d)
            if type(diameter) not in (int,float) or not 0<diameter<=d:
                raise ValueError("Invalid finished drill diameter.")
            point = sh.Point(x,-y)
            bore = point.buffer(diameter/2)
            if not profile.contains(bore):
                raise ValueError("Drill lies outside profile.")
            if not plated:
                for name in span:
                    bores[layers[name]].append(bore)
                if span!=names or set(tool)-{"plated"}:
                    raise ValueError("Unplated holes must be through and unnetted.")
                counts["nonplated_count"]+=1
                output.append(f'(footprint "NPTH" (layer "F.Cu") (at {x} {-y}) '
                              f'(pad "" np_thru_hole circle (at 0 0) (size {d} {d}) (drill {d}) (layers "*.Cu")))')
                continue
            sizes = tool.get("pad_diameters_mm",{})
            if set(sizes)-set(span):
                raise ValueError("Pad size outside drill span.")
            owners = {tool["net"]} if "net" in tool else set()
            pads = {}
            for name in span:
                layer = layers[name]
                values = flashes.get((name,x,y),set())
                if len(values)>1:
                    raise ValueError("Ambiguous flashes at drill center.")
                size = sizes.get(name,0)
                if values:
                    net,w = next(iter(values))
                    owners.add(net)
                    if name in sizes and not math.isclose(w,size,abs_tol=1e-6):
                        raise ValueError("Pad diameter disagrees with Gerber flash.")
                    size = w
                if type(size) not in (int,float) or not math.isfinite(size) or (size and size<=diameter):
                    raise ValueError("Invalid drill annulus.")
                if not size and name in pair:
                    raise ValueError("Missing end land. Supply verified circular pad diameters and net.")
                pads[layer] = size
            if len(owners)!=1 or not owners<=nets.keys():
                raise ValueError("Drill requires a single matching copper net.")
            owner = owners.pop()
            for layer,w in pads.items():
                land = point.buffer(w/2) if w else bore
                if w and ((owner,layer) not in copper or not expanded[owner,layer].covers(land)):
                    raise ValueError("Via land is missing or clipped in artwork.")
                if any(l==layer and (not w or net!=owner) and shape.intersects(land)
                       for (net,l),shape in copper.items()):
                    raise ValueError("Drill touches unexpected copper. Check antipads and land sizes.")
            for name in span:
                layer = layers[name]
                location = x,y,layer
                side = "start" if name==span[0] else "end" if name==span[-1] else "interior"
                if location in junctions:
                    prior,other,d0 = junctions[location]
                    if {side,prior}!={"start","end"} or other!=owner or diameter!=d0:
                        raise ValueError("Overlapping or incompatible stacked drills.")
                    side = "joined"
                else:
                    bores[layer].append(bore)
                junctions[location] = side,owner,diameter
            stack = " ".join(f'(layer "{k}" (size {v}))' for k,v in pads.items())
            output.append(f'(via (at {x} {-y}) (size {max(pads.values())}) (drill {diameter}) '
                          f'(layers "{layers[span[0]]}" "{layers[span[-1]]}") (padstack (mode custom) {stack}) (net {nets[owner]}))')
            counts["via_count"]+=1
            records.append(dict(name="via"+str(counts["via_count"]),net=owner,tool=key,
                                source_xy_mm=[x,y],source_span=pair,finished_mm=diameter))
    return records


def backdrills(inventory, jobs, overrides=None):
    """Bind controlled-depth tools by source XY and span, independent of via numbering."""
    mapping=inventory["layer_map"]
    result=dict(overrides or {})
    by_xy={}
    for via in inventory["vias"]:
        x,y=via["xy_mm"]
        by_xy.setdefault((round(x,6),round(-y,6)),[]).append(via)
    if not isinstance(jobs,list) or not jobs:
        raise ValueError("Expected a nonempty backdrill_files list.")
    for job in jobs:
        props=dict(job)
        start=mapping.get(props.pop("from_layer",None))
        stop=mapping.get(props.pop("stop_layer",None))
        stub=props.pop("stub_mm",None)
        if (not start or not stop or type(stub) not in (float,int) or not math.isfinite(stub)
                or stub<0 or set(props)-{"file","digits","suppression"}):
            raise ValueError("Supply source from_layer, stop_layer and residual stub_mm per backdrill file.")
        for _,x,y,d in read(props):
            matches=[v for v in by_xy.get((x,y),[]) if start in v["layers"] and stop in v["layers"][1:-1]]
            if len(matches)!=1 or not matches[0]["name"].startswith("via") or "." in matches[0]["name"]:
                raise ValueError(f"Unmatched or ambiguous backdrill at source ({x}, {y}).")
            name=matches[0]["name"]
            if name in (overrides or {}) and set(overrides[name])&{"backdrill","backdrills"}:
                raise ValueError("Conflicting manual and file-based backdrill.")
            item=result[name]=dict(result.get(name,{}))
            rows=item.setdefault("backdrills",[])
            if any(r["from_layer"]==start for r in rows):
                raise ValueError("Duplicate backdrill entry face.")
            rows.append(dict(from_layer=start,stop_layer=stop,diameter_mm=d,stub_mm=stub))
    return result
