'''Screen imported KiCad routing against explicit electrical geometry constraints.'''
import csv
from fnmatch import fnmatchcase
from html import escape
import json
import math
from pathlib import Path
import re

import shapely as sh

from .board import Board, _items, _value, _xy, _arc_track, _positive, RHO, GRID


def classify(net, groups=None):
    '''Glob overrides take precedence over conservative DDR token heuristics.'''
    matches=[name for name,patterns in (groups or {}).items()
             if any(fnmatchcase(net,pattern) for pattern in patterns)]
    if len(matches)>1:
        raise ValueError(f"Ambiguous group overrides for {net}")
    if matches:
        return matches[0]
    for kind,pattern in [("DQS",r"DQS\d*(?:_?[PNTC]|[+-])?"),
                         ("DQ",r"DQ\d+"),("CK",r"(?:CK|CLK)\d*(?:_?[PNTC]|[+-])?"),
                         ("CA",r"(?:CA|ADDR|A)\d+"),("GND",r"GND"),("power",r"V(?:DD|CC)\w*")]:
        if re.search(r"(?:^|[/_.-])"+pattern+r"$",net.upper()):
            return kind
    return "other"


def _tracks(board):
    for kind in ("segment","arc"):
        for node in _items(board.root,kind):
            width=_positive(_value(node,"width"),"trace width")
            line=(sh.LineString([_xy(node,"start"),_xy(node,"end")]) if kind=="segment"
                  else _arc_track(node,min(board.arc_tolerance,width/20)))
            if line.length<=0:
                raise ValueError("Zero length segment")
            yield board.net(node),str(_value(node,"layer")),line,width,kind


def _parallel(a,b):
    '''Project b onto the tangent of a. Return shared length and a witness.'''
    (x,y),(u,v)=a.coords
    dx,dy=(u-x)/a.length,(v-y)/a.length
    (p,q),(r,s)=b.coords
    if abs((r-p)*dy-(s-q)*dx)>1e-8*b.length:
        return 0,None
    t0,t1=sorted(((p-x)*dx+(q-y)*dy,(r-x)*dx+(s-y)*dy))
    start,end=max(0,t0),min(a.length,t1)
    return end-start,a.interpolate((start+end)/2)


PARAMS={
    "width":{"min_mm"}, "clearance":{"min_mm"},
    "parallel":{"gap_mm","max_mm"}, "neckdown":{"min_mm","max_mohm"},
    "reference":{"plane","return_net"}, "stitch":{"planes","return_net","max_mm"}
}


def solve(spec,out=None,*,checks=()):
    board=Board(spec)
    inventory=board.inventory()
    if inventory["unmodeled"]:
        raise ValueError(f"Unsupported board features {inventory['unmodeled']}")
    if not inventory["named_nets"]:
        raise ValueError("No named copper")
    board.build(set(inventory["named_nets"]))
    groups=spec.get("groups",{})
    if not isinstance(groups,dict) or any(not isinstance(patterns,list) or not patterns or
            any(not isinstance(p,str) or not p for p in patterns) for patterns in groups.values()):
        raise ValueError("Groups need nonempty arrays of glob patterns")
    classes={net:classify(net,groups) for net in sorted(inventory["named_nets"])}
    tracks=list(_tracks(board))
    copper=list(board.copper.items())
    # Spatial queries avoid testing every trace pair on large routed boards.
    straight=[t for t in tracks if t[-1]=="segment"]
    lines=sh.STRtree([t[2] for t in straight])
    max_width=max((t[3] for t in straight),default=0.)
    areas=sh.STRtree([p for _,p in copper])
    rows=[]
    log={}
    def finding(name,net,layer,xy,metric,actual,limit,other="",note=""):
        if (net,layer) not in board.copper or len(xy)!=2 or not all(math.isfinite(q) for q in xy):
            raise ValueError("Finding requires a known copper region and a finite XY position")
        if not math.isfinite(limit) or (actual is not None and not math.isfinite(actual)):
            raise ValueError("Rule measurements must be finite")
        rows.append(dict(rule=name,net=net,layer=layer,x_mm=float(xy[0]),y_mm=float(xy[1]),
            metric=metric,actual=actual,limit=limit,miss=None if actual is None else abs(actual-limit),
            other=other,note=note))
    rules=spec.get("rules",[])
    if not isinstance(rules,list) or (not rules and not checks):
        raise ValueError("Supply at least one rule")
    for rule in rules:
        name=rule["name"]
        kind=rule["kind"]
        if not isinstance(name,str) or not name or name in log:
            raise ValueError("Rule names must be unique nonempty strings")
        if kind not in PARAMS or set(rule)-PARAMS[kind]-{"name","kind","layer","group","net"} or PARAMS[kind]-set(rule):
            raise ValueError(f"Missing or unknown rule settings for {name}")
        for key in PARAMS[kind]-{"planes","plane","return_net"}:
            _positive(rule[key],key)
        layer=rule.get("layer")
        if "layer" in rule and layer not in board.layers:
            raise ValueError("Invalid layer")
        if kind=="reference" and (not layer or layer==rule["plane"] or
                (rule["return_net"],rule["plane"]) not in board.copper):
            raise ValueError("Reference needs a signal layer and separate populated plane")
        if kind=="stitch" and ("layer" in rule or not isinstance(rule["planes"],list)
                or len(rule["planes"])!=2 or len(set(rule["planes"]))!=2
                or any((rule["return_net"],p) not in board.copper for p in rule["planes"])):
            raise ValueError("Stitch requires two populated planes and no layer filter")
        def selected(n,l):
            return ((not layer or layer==l) and fnmatchcase(n,rule.get("net","*"))
                    and ("group" not in rule or rule["group"]==classes[n]))
        if not any(selected(n,l) for n,l in board.copper):
            raise ValueError(f"No matching copper for {name}")
        count=0
        first=len(rows)
        if kind=="clearance":
            for i,((net,l),geom) in enumerate(copper):
                if not selected(net,l):
                    continue
                count+=1
                for j in sorted(areas.query(geom,predicate="dwithin",distance=rule["min_mm"])):
                    (other,ol),g=copper[j]
                    if l!=ol or other==net or (j<i and selected(other,l)):
                        continue
                    gap=geom.distance(g)
                    if gap+GRID<rule["min_mm"]:
                        xy=sh.shortest_line(geom,g).interpolate(.5,normalized=True).coords[0]
                        finding(name,net,l,xy,"gap_mm",gap,rule["min_mm"],other)
        elif kind=="parallel":
            for i,(net,l,a,width,_) in enumerate(straight):
                if not selected(net,l):
                    continue
                count+=1
                radius=rule["gap_mm"]+(width+max_width)/2
                for j in sorted(lines.query(a,predicate="dwithin",distance=radius)):
                    other,ol,b,w,_=straight[j]
                    if l!=ol or other==net or (j<i and selected(other,l)):
                        continue
                    length,probe=_parallel(a,b)
                    gap=a.distance(b)-(width+w)/2
                    if gap<=rule["gap_mm"]+GRID and length>rule["max_mm"]+GRID:
                        finding(name,net,l,probe.coords[0],"parallel_mm",length,rule["max_mm"],
                                other,f"Edge gap {gap:.6g} mm")
        elif kind=="stitch":
            planes=rule["planes"]
            ret=rule["return_net"]
            stitches=[v for v in board.barrels if v.net==ret and set(planes)<=set(v.land_layers)]
            for via in board.barrels:
                if via.net==ret or not selected(via.net,via.layers[0]):
                    continue
                count+=1
                dist=min((math.dist(via.center,v.center) for v in stitches),default=None)
                if dist is None or dist>rule["max_mm"]+GRID:
                    finding(name,via.net,via.layers[0],via.center,"return_via_mm",dist,rule["max_mm"],
                            ret,"No spanning return via" if dist is None else " to ".join(planes))
        else:
            for net,l,line,width,_ in tracks:
                if not selected(net,l):
                    continue
                count+=1
                middle=line.interpolate(.5,normalized=True).coords[0]
                if kind=="reference":
                    plane=board.copper[rule["return_net"],rule["plane"]]
                    missing=sh.difference(line.buffer(width/2),plane,grid_size=GRID)
                    for patch in sh.get_parts(missing):
                        if patch.area>GRID*line.length:
                            finding(name,net,l,patch.representative_point().coords[0],"uncovered_mm2",
                                    patch.area,0.,rule["return_net"],rule["plane"])
                elif width+GRID<rule["min_mm"]:
                    if kind=="width":
                        finding(name,net,l,middle,"width_mm",width,rule["min_mm"])
                    else:
                        thickness=_positive(board.thickness.get(l),"foil thickness")
                        resistance=RHO*1e6*line.length/(width*thickness)
                        if resistance>rule["max_mohm"]:
                            finding(name,net,l,middle,"resistance_mohm",resistance,rule["max_mohm"],
                                    note=f"Width {width:.6g} mm over {line.length:.6g} mm")
        log[name]=dict(objects=count,violations=len(rows)-first,settings=rule)
    for check in checks:
        check(board,classes.copy(),finding)
    result=dict(violation_count=len(rows),net_count=len(classes),groups=classes,
                checks=log,violations=rows,board_sha256=board.digest,
                warnings=["Geometric screening with nominal copper. No EM coupling or current redistribution solve."])
    for name,entry in log.items():
        if not entry["objects"]:
            result["warnings"].append(f"{name} checked no eligible objects.")
    if out is not None:
        out=Path(out)
        out.mkdir(exist_ok=True,parents=True)
        with (out/"violations.csv").open("w",newline="",encoding="utf8") as stream:
            writer=csv.writer(stream)
            writer.writerow("rule net layer x_mm y_mm metric actual limit miss other note".split())
            for row in rows:
                writer.writerow(["'"+v if isinstance(v,str) and v.lstrip().startswith(("=","+","-","@")) else v
                                 for v in row.values()])
        _render(board,result,out/"report.html")
    return result

def _render(board,result,path):
    xmin,ymin,xmax,ymax=sh.total_bounds(list(board.copper.values()))
    pad=max(xmax-xmin,ymax-ymin)*.04
    bounds=f"{xmin-pad} {ymin-pad} {xmax-xmin+2*pad} {ymax-ymin+2*pad}"
    polygons=[]
    for (net,layer),geom in board.copper.items():
        for poly in sh.get_parts(geom):
            if poly.geom_type!="Polygon":
                continue
            rings=[poly.exterior,*poly.interiors]
            d=" ".join("M"+" ".join(f"{x:.12g},{y:.12g}" for x,y in ring.coords)+"Z" for ring in rings)
            polygons.append(f'<path data-net="{escape(net)}" data-layer="{escape(layer)}" d="{d}">'
                            f'<title>{escape(net+" / "+layer)}</title></path>')
    markers=[]
    table=[]
    for i,row in enumerate(result["violations"]):
        x,y=row["x_mm"],row["y_mm"]
        markers.append(f'<circle data-i="{i}" cx="{x}" cy="{y}" r="{pad*.27}"><title>{i+1}</title></circle>')
        values=[row[k] for k in ("rule","layer","net","other","metric","actual","limit","miss","note")]
        table.append(f'<tr data-i="{i}"><td><button>{i+1}</button></td><td>{x:.4f}, {y:.4f}</td>'+
                     "".join("<td>"+(f"{v:.6g}" if isinstance(v,float) else escape(str(v)))+"</td>" for v in values)+"</tr>")
    path.write_text('''<!doctype html><html lang=en><meta charset=utf-8>
<title>OpenEMLab routing checks</title>
<style>body{margin:3vw auto;max-width:1250px;padding:1em;font:15px system-ui;color:#113344;background:#eff5fa}
svg{width:100%;height:36vh;background:white;border-radius:1em}
path{fill:#42879a;opacity:.35;fill-rule:evenodd}path.dim{opacity:.09}path.hot{fill:#026759;opacity:.9}
circle{fill:#d43c17;cursor:pointer;opacity:.5}circle.hot{opacity:1;stroke:#761c06;stroke-width:2;vector-effect:non-scaling-stroke}
div{overflow:auto;max-height:37vh}table{background:white;width:100%;border-spacing:0;font-size:14px}
th,td{padding:.5em;text-align:left;white-space:nowrap}th{background:#123047;color:white;position:sticky;top:0}
button{padding:.4em .7em;border:0;background:#126965;color:white;border-radius:.3em;cursor:pointer}
tr:hover,tr.hot{background:#ffecd5}tr{cursor:pointer}pre{white-space:pre-wrap}</style>
<b>OPENEMLAB / ROUTING CHECKS</b><h1>'''+str(result["violation_count"])+''' findings</h1>
<p>Select a row or marker to inspect the copper and layer. All coordinates are in board millimetres.</p>
<svg viewBox="'''+bounds+'">'+"".join(polygons+markers)+'''</svg><button id="reset">Show all</button> <output></output>
<div><table><thead><tr><th>ID</th><th>X, Y</th><th>Rule</th><th>Layer</th><th>Net</th><th>Related</th>
<th>Metric</th><th>Value</th><th>Limit</th><th>Miss</th><th>Note</th></tr></thead><tbody>'''+"".join(table)+'''</tbody></table></div>
<details open><summary>Rule coverage and assumptions</summary><pre>'''+escape(json.dumps(
        {k:v for k,v in result.items() if k!="violations"},indent=2))+'''</pre></details>
<script>
const list=document.querySelectorAll("tbody tr"),paths=document.querySelectorAll("path"),items=document.querySelectorAll("[data-i]");
function select(i){
 const row=list[i],cells=row?.cells;
 const layer=cells?.[3].textContent,net=cells?.[4].textContent,other=cells?.[5].textContent;
 document.querySelector("output").textContent=row?layer+" / "+net+" / "+cells[2].textContent:"";
 for(const p of paths){
  p.classList.toggle("hot",p.dataset.layer===layer&&p.dataset.net===net);
  p.classList.toggle("dim",!!row&&p.dataset.layer!==layer&&p.dataset.net!==other)
 }
 for(const item of items)item.classList.toggle("hot",item.dataset.i===i);
 if(row)row.scrollIntoView({block:"nearest"})
}
for(const item of items)item.onclick=()=>select(item.dataset.i);
document.querySelector("#reset").onclick=()=>select(null)
</script></html>''',encoding="utf8")
