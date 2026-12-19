"""Neutral stack transfer and constrained sequential lamination scheduling."""
import csv
from functools import lru_cache
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory

import sexpdata as sx
from . import report, routes
from .board import Board, _get, _items, _positive
from .boardedit import _blank, _row


def _read(spec):
    if ("file" in spec)==("layers" in spec):
        raise ValueError("Choose layers or file")
    if "file" in spec:
        with Path(spec["file"]).open(encoding="utf-8-sig",newline="") as stream:
            rows=list(csv.DictReader(stream))
    else:
        rows=spec["layers"]
    if not 3<=len(rows)<=63 or len(rows)%4!=3:
        raise ValueError("Use 2..32 even copper layers alternating with dielectric")
    result=[]
    seen=set()
    for i,row in enumerate(rows):
        kind=row["kind"]
        name=row["source"]
        if not name.strip() or name in seen:
            raise ValueError("Unique nonempty source names required")
        seen.add(name)
        t=_positive(float(row["thickness_mm"]),"thickness")
        if i%2:
            if kind not in ("core","prepreg"):
                raise ValueError("Expected core or prepreg dielectric")
            key=f"dielectric {1+i//2}"
            er=_positive(float(row["er"]),"er")
            loss=float(row["tan_delta"])
            if er<1 or not 0<=loss<=1:
                raise ValueError("Invalid dielectric properties")
        else:
            if kind!="copper":
                raise ValueError("Expected copper")
            key="F.Cu" if i==0 else "B.Cu" if i==len(rows)-1 else f"In{i//2}.Cu"
            er=loss=None
        if row.get("layer",key)!=key:
            raise ValueError("Unexpected physical layer order")
        ref=row.get("reference_hz")
        result.append(dict(source=name,layer=key,kind=kind,thickness_mm=t,er=er,tan_delta=loss,
                           reference_hz=_positive(float(ref),"reference_hz") if ref else None))
    return result


def plan(rows,spec):
    """Find minimum serial depth with parallel press capacity and bounded fan-in."""
    labels=[row["source"] for row in rows[::2]]
    limit=spec.get("max_inputs",3)
    if type(limit)!=int or not 2<=limit<=4:
        raise ValueError("Choose 2..4 subassemblies per press")
    cores={(i,i+1) for i,g in enumerate(rows[1::2]) if g["kind"]=="core"}
    required=set(cores)
    drills=[]
    for via in spec.get("drills",[]):
        a,b=(labels.index(name) for name in via["span"])
        if a>=b:
            raise ValueError("Order drill span top to bottom")
        depth=sum(r["thickness_mm"] for r in rows[2*a:2*b+1])
        ratio=depth/_positive(via["diameter_mm"],"drill")
        drills.append(dict(span=[labels[a],labels[b]],depth_mm=depth,aspect_ratio=ratio,
                           passes=ratio<=_positive(via["max_aspect"],"aspect limit")))
        required.add((a,b))
    # A mandatory subassembly must be wholly inside or outside any chosen child.
    for (a,b),(c,d) in combinations(sorted(required),2):
        if a<c<=b<d:
            raise ValueError("Crossing mandatory spans require incompatible subassemblies")

    @lru_cache(None)
    def best(a,b):
        if a==b or (a,b) in cores:
            return 0,[]
        blocked=set()
        for left,right in required:
            if a<=left<right<=b and (a,b)!=(left,right):
                blocked.update(range(left+1,right+1))
        cuts=sorted(set(range(a+1,b+1))-blocked)
        winner=None
        for n in range(1,min(limit-1,len(cuts))+1):
            for selected in combinations(cuts,n):
                pos=(a,*selected,b+1)
                spans=list(zip(pos,[x-1 for x in pos[1:]]))
                children=[best(lo,hi) for lo,hi in spans]
                level=1+max(x for x,_ in children)
                steps=[s for _,steps in children for s in steps]
                steps.append(dict(round=level,span=[labels[a],labels[b]],
                                  inputs=[[labels[x],labels[y]] for x,y in spans]))
                if winner is None or (level,len(steps))<(winner[0],len(winner[1])):
                    winner=level,steps
        if winner is None:
            raise ValueError("No valid press schedule")
        return winner
    depth,actions=best(0,len(labels)-1)
    actions=sorted(actions,key=lambda a:a["round"])
    for drill in drills:
        drill["after_round"]=next((s["round"] for s in actions if drill["span"]==s["span"]),0)
    return depth,actions,drills


def _transfer(rows,spec):
    cfg=dict(size_mm=[40,24],nets=["DP+","DP-","GND"],foil_mm=[v["thickness_mm"] for v in rows[::2]],
             dielectrics=rows[1::2])
    root=_blank(cfg)
    stack=_get(_get(root,"setup"),"stackup")
    for layer,row in zip(_items(stack,"layer"),rows):
        if row["kind"]!="copper":
            _get(layer,"type")[1]=row["kind"]
            layer.append(_row("material",row["source"]))
            if row["reference_hz"]:
                layer.append(_row("spec_frequency",row["reference_hz"]))
    if "board" in spec:
        board=Board(dict(board=spec["board"]))
        if board.layers!=[v["layer"] for v in rows[::2]]:
            raise ValueError("Copper layer order must match the destination")
        setup=_get(board.root,"setup")
        if not setup or not _get(setup,"stackup") or not _get(_get(board.root,"general"),"thickness"):
            raise ValueError("Destination requires stackup and overall thickness")
        if any(str(x[1]) not in board.layers and not str(x[1]).startswith("dielectric ") for x in board.stack):
            raise ValueError("Refuse to discard surface layers")
        setup[setup.index(_get(setup,"stackup"))]=stack
        _get(_get(board.root,"general"),"thickness")[1]=sum(r["thickness_mm"] for r in rows)
        return board.root
    for number,y in enumerate([11.8,12.2],1):
        root.append(_row("segment",_row("start",2,y),_row("end",38,y),_row("width",.2),
                         _row("layer","F.Cu"),_row("net",number)))
    pts=_row("pts",*[_row("xy",x,y) for x,y in [(1,1),(39,1),(39,23),(1,23)]])
    ref=_row("layer",rows[2]["layer"])
    root.append(_row("zone",_row("net",3),_row("net_name","GND"),ref,_row("polygon",pts),
                     _row("filled_polygon",ref,pts)))
    return root


def solve(spec,out=None):
    rows=_read(spec)
    depth,actions,drills=plan(rows,spec)
    with TemporaryDirectory() as folder:
        p=Path(folder)/"buildup.kicad_pcb"
        p.write_text(sx.dumps(_transfer(rows,spec))+"\n",encoding="utf8")
        b=Board(dict(board=p))
        if len(b.z)!=len(rows[::2]):
            raise ValueError("Unresolved physical stack")
        result=dict(headline=f"{depth} sequential press rounds",press_rounds=depth,presses=len(actions),
                    layers=rows,actions=actions,drills=drills,failed_drills=sum(not d["passes"] for d in drills),
                    copper_layers=len(b.layers),thickness_mm=sum(r["thickness_mm"] for r in rows),
                    depth_mm=b.z,sha256=b.digest,
                    warnings=["Cores arrive bonded. Unlimited parallel presses per round. Drill spans require exact subassemblies. No resin flow, registration, laser drilling or fabrication approval."])
        if "board" not in spec:
            probe=routes.extract(dict(board=str(p),nets=["DP+","DP-"],reference_net="GND"))
            result["coupon"]=dict(height_mm=probe["height_mm"],below_layers=probe["below_layers"])
        if out:
            out=Path(out)
            out.mkdir(parents=True,exist_ok=True)
            targets=[out/k for k in ("buildup.kicad_pcb","stackup.csv","report.html")]
            if any(t.exists() and t.samefile(spec[k]) for k in ("board","file") if k in spec for t in targets):
                raise ValueError("Choose separate output folder")
            targets[0].write_bytes(p.read_bytes())
            with targets[1].open("w",newline="",encoding="utf8") as stream:
                writer=csv.DictWriter(stream,fieldnames=list(rows[0]))
                writer.writeheader()
                for r in rows:
                    name=r["source"]
                    writer.writerow(dict(r,source="'"+name if name.lstrip().startswith(("=","+","-","@")) else name))
            report.render(targets[2],"Stack transfer and press plan",result,[
                dict(name="Copper midplane depth",x=list(range(1,len(b.layers)+1)),xunit="layer",
                     yunit="mm",lines={"Depth from top copper center":[b.z[k] for k in b.layers]})])
        return result
