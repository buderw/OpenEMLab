"""Single-metal DEF SPECIALNETS stripe to lumped DC resistance graph."""
from pathlib import Path
import re
import numpy as np
from . import report,circuit
from .materials import _number


def _routes(spec):
    path=Path(spec["file"])
    if path.suffix.lower()!=".def":
        raise ValueError("Choose a DEF layout")
    text=re.sub(r"#[^\n]*","",path.read_text(encoding="utf-8-sig"))
    units=re.findall(r"\bUNITS\s+DISTANCE\s+MICRONS\s+(\d+)\s*;",text,re.I)
    blocks=re.findall(r"\bSPECIALNETS\s+(\d+)\s*;(.*?)\bEND\s+SPECIALNETS\b",text,re.I|re.S)
    if len(units)!=1 or not int(units[0]) or len(blocks)!=1:
        raise ValueError("Expected DEF units and one SPECIALNETS block")
    count,body=blocks[0]
    entries=body.split(";")
    if entries[-1].strip() or len(entries)-1!=int(count):
        raise ValueError("Invalid special net count")
    matches=[m.group(1) for line in entries if (m:=re.match(r"\s*-\s+"+re.escape(spec["net"])+r"\s+(.*)",line,re.S))]
    if len(matches)!=1:
        raise ValueError("Choose one declared special net")
    data=re.sub(r"^(?:\s*\(\s*\S+\s+\S+\s*\))*","",matches[0])
    data=re.sub(r"\+\s*USE\s+(POWER|GROUND)\b","",data,flags=re.I)
    paths=re.split(r"\+\s*(?:ROUTED|FIXED)\s+|\bNEW\s+",data,flags=re.I)
    if paths[0].strip() or len(paths)==1:
        raise ValueError("Only power and ground routed stripes supported")
    edges=[]
    for route in paths[1:]:
        header=re.match(r"(\S+)\s+(\d+)\s*(?:\+\s*SHAPE\s+STRIPE\s*)?",route,re.I)
        if not header or header[1]!=spec["layer"] or not int(header[2]):
            raise ValueError("Use positive widths on the selected layer")
        route=route[header.end():].strip()
        points=[]
        while route:
            m=re.match(r"\(\s*(-?\d+|\*)\s+(-?\d+|\*)\s*\)",route)
            if not m or not points and "*" in m.groups():
                raise ValueError("Unsupported routing point, via or extension")
            p=tuple(points[-1][i] if v=="*" else int(v) for i,v in enumerate(m.groups()))
            if points:
                a=points[-1]
                if sum(x!=y for x,y in zip(a,p))!=1:
                    raise ValueError("Use nonzero Manhattan segments")
                edges.append((*sorted((a,p)),int(header[2])))
            points.append(p)
            route=route[m.end():].strip()
        if len(points)<2 or len(edges)>256:
            raise ValueError("Use two or more points and at most 256 segments")
    return edges,int(units[0])


def solve(spec,out=None):
    edges,scale=_routes(spec)
    sheet=_number(spec,"sheet_ohm",minimum=1e-15)
    supply=_number(spec,"supply_V",minimum=1e-15)
    nodes={p for a,b,w in edges for p in (a,b)}
    for i,(a,b,w) in enumerate(edges):
        for x,y,_ in edges[:i]:
            lo=max(a[0],x[0]),max(a[1],x[1])
            hi=min(b[0],y[0]),min(b[1],y[1])
            if all(l<=h for l,h in zip(lo,hi)):
                if lo!=hi:
                    raise ValueError("Overlapping collinear paths")
                nodes.add(lo)

    def contact(xy):
        p=np.asarray(xy,float)*scale
        if p.shape!=(2,) or not np.isfinite(p).all() or np.max(abs(p-np.round(p)))>1e-6:
            raise ValueError("Expected a contact on the database grid")
        point=tuple(map(round,p))
        if not any(a[0]<=point[0]<=b[0] and a[1]<=point[1]<=b[1] for a,b,_ in edges):
            raise ValueError("Contact outside routing centerline")
        nodes.add(point)
        return point

    source=contact(spec["source_um"])
    loads=[(contact(l["at_um"]),_number(l,"current_A",minimum=1e-12)) for l in spec["loads"]]
    if not loads or len(nodes)>120 or len(loads)>32:
        raise ValueError("Use 1 to 32 loads and at most 120 junctions")
    names={p:f"n{i}" for i,p in enumerate(sorted(nodes))}
    deck=[f"V1 {names[source]} 0 {supply}"]
    deck.extend(f"I{i} {names[p]} 0 {current}" for i,(p,current) in enumerate(loads))
    branches=[]
    for a,b,w in edges:
        points=sorted(p for p in nodes if a[0]<=p[0]<=b[0] and a[1]<=p[1]<=b[1])
        for x,y in zip(points,points[1:]):
            r=sheet*(sum(y)-sum(x))/w
            deck.append(f"R{len(branches)} {names[x]} {names[y]} {r}")
            branches.append((names[x],names[y],r))
    seen={names[source]}
    for _ in nodes:
        for a,b,_ in branches:
            if a in seen or b in seen:
                seen.update([a,b])
    if len(seen)!=len(names):
        raise ValueError("Disconnected metal network")
    output=circuit.solve(dict(devices=deck,probe=[names[loads[0][0]],"0"]))
    volt=output["nodes_V"]
    loss=sum((volt[a]-volt[b])**2/r for a,b,r in branches)
    drops=[supply-volt[names[p]] for p,i in loads]
    result=dict(headline=f"{max(drops)*1000:.4g} mV maximum drop",peak_drop_V=max(drops),loss_W=loss,
                nodes=[dict(name=name,x_um=p[0]/scale,y_um=p[1]/scale,V=volt[name]) for p,name in names.items()],
                drops_V=drops,assumptions=spec,warnings=["Selected special net only. Ideal ground, centerline junctions and constant sheet resistance. No vias, metal crowding or pin extraction."])
    if out:
        root=Path(out)
        root.mkdir(parents=True,exist_ok=True)
        (root/"model.cir").write_text("\n".join(["DEF stripe network",*deck,".end",""]),encoding="ascii")
        report.render(root/"report.html","DEF special-net power grid",result,[
            dict(name="Voltage drop by load",x=list(range(len(loads))),xunit="load",yunit="V",lines={"Drop":drops})] if len(loads)>1 else [])
    return result
