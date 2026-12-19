"""Scripted, copy-on-write KiCad coupon editing and snapped centreline measurements."""
from html import escape
from itertools import combinations
from math import cos, sin, dist, radians, isfinite
from pathlib import Path
from tempfile import TemporaryDirectory

import sexpdata as sx
import shapely as sh

from .board import Board, GRID, _get, _items, _value, _xy, _positive
from . import report, connectivity


def _row(key,*args):
    return [sx.Symbol(key),*args]


def _number(x):
    if type(x) not in (float,int) or not isfinite(x):
        raise ValueError("Finite numeric coordinate required")
    return float(x)


def point(xy,frame):
    """Transform local XY in mm into board coordinates, rotating toward positive y."""
    x,y=map(_number,xy)
    a=radians(_number(frame.get("angle_deg",0)))
    u,v=map(_number,frame.get("origin_mm",[0,0]))
    return [round(u+x*cos(a)-y*sin(a),6), round(v+x*sin(a)+y*cos(a),6)]


def _blank(cfg):
    x,y=point(cfg["size_mm"],{})
    if min(x,y)<=0:
        raise ValueError("Positive board dimensions required")
    foils=cfg["foil_mm"]
    gaps=cfg["dielectrics"]
    if not 2<=len(foils)<=32 or len(foils)%2 or len(gaps)!=len(foils)-1:
        raise ValueError("Supply even layer count and one dielectric in each gap")
    layers=_row("layers")
    stack=_row("stackup")
    height=0.
    for i,t in enumerate(foils):
        last=i==len(foils)-1
        key="F.Cu" if i==0 else "B.Cu" if last else f"In{i}.Cu"
        layers.append([31 if last else i,key,sx.Symbol("signal")])
        height+=_positive(t,"foil")
        stack.append(_row("layer",key,_row("type","copper"),_row("thickness",t)))
        if last:
            break
        gap=gaps[i]
        depth=_positive(gap["thickness_mm"],"dielectric")
        er=_positive(gap["er"],"permittivity")
        loss=_number(gap["tan_delta"])
        if er<1 or not 0<=loss<=1:
            raise ValueError("Check dielectric constants")
        height+=depth
        stack.append(_row("layer",f"dielectric {i+1}",_row("type","core"),_row("thickness",depth),
                          _row("epsilon_r",er),_row("loss_tangent",loss)))
    layers.append([44,"Edge.Cuts",sx.Symbol("user")])
    nets=cfg["nets"]
    if not nets or any(not isinstance(n,str) or not n.strip() for n in nets) or len(set(nets))!=len(nets):
        raise ValueError("Unique named nets required")
    return _row("kicad_pcb",_row("version",20240108),_row("generator","OpenEMLab"),
                _row("general",_row("thickness",height)),layers,_row("setup",stack),
                *[_row("net",i,n) for i,n in enumerate(["",*nets])],
                _row("gr_rect",_row("start",0,0),_row("end",x,y),_row("layer","Edge.Cuts"),
                     _row("stroke",_row("width",.05),_row("type",sx.Symbol("default"))),
                     _row("fill",sx.Symbol("none"))))


def _apply(board,op,frames):
    kind=op["op"]
    fields={
        "route":{"points_mm","width_mm","net","layer","frame"},
        "via":{"at_mm","size_mm","drill_mm","net","frame","lands_mm"},
        "segment":{"id","start_mm","end_mm","width_mm","frame"},
        "padstack":{"id","lands_mm","drill_mm"},
    }
    if kind not in fields or set(op)-fields[kind]-{"op"}:
        raise ValueError("Unknown operation or fields")
    key=op.get("frame","board")
    if key not in frames:
        raise ValueError("Unknown frame")
    frame=frames[key]
    if kind in ("route","via"):
        ids=[i for i,n in board.net_names.items() if n==op["net"] and i]
        if len(ids)!=1:
            raise ValueError("Expected declared net")
        net=_row("net",ids[0])
    if kind=="route":
        path=[point(x,frame) for x in op["points_mm"]]
        w=_positive(op["width_mm"],"width")
        if op["layer"] not in board.layers or len(path)<2:
            raise ValueError("Choose copper layer and at least two points")
        for a,b in zip(path,path[1:]):
            if a==b:
                raise ValueError("Zero-length segment")
            board.root.append(_row("segment",_row("start",*a),_row("end",*b),_row("width",w),
                                   _row("layer",op["layer"]),net))
        return
    if kind=="via":
        obj=_row("via",_row("at",*point(op["at_mm"],frame)),_row("size",_positive(op["size_mm"],"size")),
                 _row("drill",_positive(op["drill_mm"],"drill")),_row("layers",board.layers[0],board.layers[-1]),net)
        board.root.append(obj)
    else:
        items=list(_items(board.root,"via" if kind=="padstack" else "segment"))
        i=op["id"]
        if type(i)!=int or not 1<=i<=len(items):
            raise ValueError("Expected one-based feature ID")
        obj=items[i-1]
        if _get(obj,"locked"):
            raise ValueError("Cannot edit locked features")
    if kind=="segment":
        if not {"width_mm","start_mm","end_mm"}&op.keys():
            raise ValueError("Choose segment change")
        if "width_mm" in op:
            _get(obj,"width")[1]=_positive(op["width_mm"],"width")
        for end in ("start","end"):
            if end+"_mm" in op:
                _get(obj,end)[1:3]=point(op[end+"_mm"],frame)
        if _xy(obj,"start")==_xy(obj,"end"):
            raise ValueError("Zero-length segment")
        return
    if "drill_mm" in op:
        _get(obj,"drill")[1]=_positive(op["drill_mm"],"drill")
    if "lands_mm" in op:
        span=board._span(obj)
        sizes=op["lands_mm"]
        if set(sizes)!=set(span) or not sizes[span[0]] or not sizes[span[-1]]:
            raise ValueError("Supply complete padstack with retained outer lands")
        if any(_get(obj,k) for k in ("remove_unused_layers","start_end_only","backdrill")):
            raise ValueError("Conflicting automatic land removal or backdrill")
        if _get(obj,"padstack"):
            obj.remove(_get(obj,"padstack"))
        _get(obj,"size")[1]=_positive(sizes[span[0]],"top land")
        obj.append(_row("padstack",_row("mode",sx.Symbol("custom")),
                        *[_row("layer",layer,_row("size",_number(sizes[layer]))) for layer in span]))
    elif kind=="padstack" and "drill_mm" not in op:
        raise ValueError("Choose padstack change")


def _check(board,clearance):
    info=board.inventory()
    if info["unmodeled"]:
        raise ValueError("Resolve unmodeled copper before editing")
    rects=[x for x in _items(board.root,"gr_rect") if str(_value(x,"layer"))=="Edge.Cuts"]
    if len(rects)!=1 or any(str(_value(x,"layer"))=="Edge.Cuts" and str(x[0])!="gr_rect"
                             for x in board.root[1:] if isinstance(x,list)):
        raise ValueError("Editor requires one rectangular board outline")
    outline=sh.box(*_xy(rects[0],"start"),*_xy(rects[0],"end"))
    board.build(set(info["named_nets"]))
    if not board.copper or any(not outline.covers(g) for g in board.copper.values()):
        raise ValueError("Empty board or copper outside outline")
    for vias in combinations(board.barrels,2):
        if set(vias[0].layers)&set(vias[1].layers) and vias[0].bore.intersects(vias[1].bore):
            raise ValueError("Overlapping drills")
    gaps=[dict(layer=l,net_a=a,net_b=b,gap_mm=u.distance(v))
          for ((a,l),u),((b,m),v) in combinations(board.copper.items(),2) if l==m and a!=b]
    if any(g["gap_mm"]+GRID<clearance for g in gaps):
        raise ValueError("Copper clearance violation")
    data=connectivity.inventory(board)
    if data["split_nets"] or data["unresolved"]:
        raise ValueError("Split net or unresolved terminal")
    return data,gaps


def _view(board):
    colors=["#10756e","#bc5524","#4158ae","#893885"]
    anchors={}
    for i,item in enumerate(_items(board.root,"segment"),1):
        for end in ("start","end"):
            anchors[f"Segment {i} {end}"]=_xy(item,end)
    for via in board.barrels:
        anchors[via.name]=via.center
    for name,(_,pad) in board.contacts.items():
        anchors[name]=pad.centroid.coords[0]
    bounds=sh.total_bounds(list(board.copper.values()))
    x,y,u,v=bounds
    radius=max(u-x,v-y)/130
    pad=radius*3
    svg=[f'<section><h3>Snap ruler</h3><p>Select two track endpoints, pad centers or drills. All layers overlap in this view.</p>',
         '<output id="distance">Choose a center.</output>',
         f'<svg viewBox="{x-pad} {y-pad} {u-x+2*pad} {v-y+2*pad}" style="width:100%;max-height:520px">']
    for j,((net,layer),g) in enumerate(board.copper.items()):
        svg.append(f'<g opacity=".6"><title>{escape(net+" / "+layer)}</title>{g.svg(scale_factor=radius/80,fill_color=colors[j%4])}</g>')
    svg.append(f'<line id="ruler" stroke="#a11552" stroke-width="{radius/3}"/>')
    for name,(a,b) in anchors.items():
        svg.append(f'<circle tabindex="0" role="button" aria-label="{escape(name)}" cx="{a}" cy="{b}" r="{radius}" fill="#10273c" stroke="white" stroke-width="{radius/4}" style="cursor:pointer"><title>{escape(name)}</title></circle>')
    svg.append("""</svg></section><script>
let first;
const readout=document.getElementById('distance'), ruler=document.getElementById('ruler');
for(const dot of document.querySelectorAll('circle[role=button]')){
 function pick(){
  const x=+dot.getAttribute('cx'), y=+dot.getAttribute('cy'), label=dot.getAttribute('aria-label');
  if(!first){
   first={x,y,label};
   readout.textContent=label+' ('+x+', '+y+') mm';
   ruler.setAttribute('visibility','hidden');
  }else{
   const dx=x-first.x, dy=y-first.y;
   for(const [k,v] of Object.entries({x1:first.x,y1:first.y,x2:x,y2:y}))ruler.setAttribute(k,v);
   ruler.setAttribute('visibility','visible');
   readout.textContent=first.label+' to '+label+'   '+Math.hypot(dx,dy).toFixed(5)+' mm    dx '+dx.toFixed(5)+'    dy '+dy.toFixed(5);
   first=null;
  }
 }
 dot.onclick=pick;
 dot.onkeydown=e=>{if(e.key==='Enter'||e.key===' '){e.preventDefault();pick()}};
}
</script>""")
    return "".join(svg)


def solve(spec,out=None):
    if ("board" in spec)==("create" in spec):
        raise ValueError("Choose board or create")
    frames=spec.get("frames",{})
    if "board" in frames or any(set(f)-{"origin_mm","angle_deg"} for f in frames.values()):
        raise ValueError("Invalid coordinate frame")
    clearance=_number(spec.get("clearance_mm",0))
    if clearance<0:
        raise ValueError("Negative clearance")
    with TemporaryDirectory() as tmp:
        path=Path(tmp)/"coupon.kicad_pcb"
        if "create" in spec:
            path.write_text(sx.dumps(_blank(spec["create"])),encoding="utf8")
        source=Board(dict(board=spec.get("board",path)))
        original_length=sum(dist(_xy(s,'start'),_xy(s,'end')) for s in _items(source.root,'segment'))
        before=source.inventory()["named_nets"]
        for op in spec["operations"]:
            _apply(source,op,dict(board={},**frames))
        content=sx.dumps(source.root)+"\n"
        path.write_text(content,encoding="utf8")
        edited=Board(dict(board=path))
        info,gaps=_check(edited,clearance)
        length=sum(dist(_xy(s,"start"),_xy(s,"end")) for s in _items(edited.root,"segment"))
        result=dict(headline=f"{length:.3f} mm straight routing",straight_length_mm=length,
                    straight_delta_mm=length-original_length,changes=spec["operations"],before=before,after=edited.inventory()["named_nets"],
                    clearance_mm=clearance,gaps=gaps,connectivity=info,
                    padstacks={v.name:v.pad_diameters_mm for v in edited.barrels},
                    warnings=["Simulation copy only. Zone fills remain fixed. Run CAD DRC and verify pad and net connectivity."])
        if out:
            out=Path(out)
            target=out/"edited.kicad_pcb"
            page=out/"report.html"
            if "board" in spec and any(p.exists() and p.samefile(source.path) for p in (target,page)):
                raise ValueError("Output would overwrite source")
            out.mkdir(parents=True,exist_ok=True)
            target.write_bytes(path.read_bytes())
            report.render(page,"Board geometry editor",result,[])
            page.write_text(page.read_text(encoding="utf8").replace("<main></main>",_view(edited)+"<main></main>"),encoding="utf8")
        return result
