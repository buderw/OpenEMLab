"""Plan and validate DC copper changes in a separate KiCad simulation copy."""
from pathlib import Path
from tempfile import TemporaryDirectory
import csv
import math

import numpy as np
import sexpdata as sx
import shapely as sh

from . import board, boardedit, connectivity, report
from .board import _get, _items, _xy, _value, _positive
from .boardedit import _row, point


class Plan:
    """Compose a serializable plan, separately from applying it."""
    def __init__(self, path, dc, **options):
        self.spec=dict(options,board=str(path),dc=dc,operations=[])

    def add(self, operation, **fields):
        self.spec["operations"].append(dict(op=operation,**fields))
        return self

    def plane(self, net, layer, bounds_mm):
        return self.add("plane",net=net,layer=layer,bounds_mm=bounds_mm)

    def repair(self, *ids):
        return self.add("remove_isolated",ids=list(ids))

    def run(self, out=None):
        return solve(self.spec,out)


def inspect(source):
    """Find straight segments whose entire island contains nothing else."""
    model=board.Board(dict(board=source))
    model.build(set(model.inventory()["named_nets"]))
    info=connectivity.inventory(model)
    candidates=[]
    tracks=list(_items(model.root,"segment"))
    for i,track in enumerate(tracks,1):
        if _get(track,"locked") or sx.Symbol("locked") in track:
            continue
        net=model.net(track)
        if net not in info["split_nets"]:
            continue
        layer=str(_value(track,"layer"))
        wire=sh.LineString([_xy(track,"start"),_xy(track,"end")]).buffer(_value(track,"width")/2)
        # Geometric isolation must include same-net overlaps and buried hardware.
        islands=sh.get_parts(model.copper[net,layer])
        for island in islands:
            if not island.covers(wire.centroid):
                continue
            if any(island.intersects(v.bore.buffer(1e-5)) for v in model.barrels if layer in v.layers):
                continue
            if any(island.intersects(pad) for (_,l),pad in model.contacts.values() if l==layer):
                continue
            if any(layer==str(_value(t,"layer")) and t is not track and
                   island.intersects(sh.LineString([_xy(t,"start"),_xy(t,"end")]))
                   for t in tracks):
                continue
            if island.symmetric_difference(wire).area<1e-5:
                candidates.append(dict(id=i,net=net,layer=layer,area_mm2=island.area))
    return dict(split_nets=info["split_nets"],unresolved=info["unresolved"],isolated=candidates)


def _plane(model,op):
    net,layer=op["net"],op["layer"]
    ids=[i for i,n in model.net_names.items() if i and n==net]
    if len(ids)!=1 or layer not in model.layers or set(op)!={"op","net","layer","bounds_mm"}:
        raise ValueError("Expected declared net, layer and rectangular bounds")
    x,y,u,v=op["bounds_mm"]
    x,y=point([x,y],{})
    u,v=point([u,v],{})
    if not x<u or not y<v:
        raise ValueError("Invalid plane extent")
    pts=_row("pts",*[_row("xy",a,b) for a,b in ((x,y),(u,y),(u,v),(x,v))])
    model.root.append(_row("zone",_row("net",ids[0]),_row("net_name",net),_row("layer",layer),
                           _row("polygon",pts),_row("filled_polygon",_row("layer",layer),pts)))


def _windows(data, pitch, threshold):
    fields=data["fields"]
    xy=np.array(fields["nodes_m"])*1000
    centroids=xy[np.array(fields["triangles"])].mean(axis=1)
    groups={}

    def accumulate(net,layer,center,j,loss):
        if j<threshold:
            return
        x,y=[math.floor(coord/pitch)*pitch for coord in center]
        row=groups.setdefault((net,layer,x,y),dict(net=net,layer=layer,x0_mm=x,y0_mm=y,
                              x1_mm=x+pitch,y1_mm=y+pitch,peak_A_mm2=0.,flagged_W=0.,samples=0))
        row["peak_A_mm2"]=max(row["peak_A_mm2"],j)
        row["flagged_W"]+=loss
        row["samples"]+=1

    for sheet in data["mesh"]["sheets"].values():
        start=sheet["first_triangle"]
        for i in range(start,start+sheet["triangle_count"]):
            vector=fields["J_A_per_m2"][i]
            if vector is not None:
                accumulate(sheet["net"],sheet["layer"],centroids[i],math.hypot(*vector)*1e-6,
                           fields["element_loss_W"][i])
    for via in data["board"]["barrels"]:
        current=data["vias"][via["name"]]
        if current["current_A"] is not None:
            p=via["plating_mm"]
            j=abs(current["current_A"])/(math.pi*p*(via["drill_mm"]+p))
            accumulate(via["net"],"-".join(via["layers"]),via["xy_mm"],j,current["loss_W"])
    return sorted(groups.values(),key=lambda row:-row["flagged_W"])


def solve(spec,out=None):
    path=Path(spec["board"])
    model=board.Board(dict(board=path))
    audit=inspect(path)
    candidates={item["id"] for item in audit["isolated"]}
    clearance=boardedit._number(spec.get("clearance_mm",0.))
    if clearance<0:
        raise ValueError("Negative clearance")
    config=spec["dc"]
    before=board.solve(dict(config,board=path,fields=False))
    for index,op in enumerate(spec["operations"]):
        if op["op"]=="remove_isolated":
            ids=op["ids"]
            if (index or not ids or any(type(i)!=int or i not in candidates for i in ids)
                    or len(set(ids))!=len(ids)):
                raise ValueError("Remove confirmed isolated segment IDs in the first operation")
            for segment in [list(_items(model.root,"segment"))[i-1] for i in ids]:
                model.root.remove(segment)
        elif op["op"]=="plane":
            _plane(model,op)
        else:
            boardedit._apply(model,op,{"board":{}})
    content=sx.dumps(model.root)+"\n"
    with TemporaryDirectory() as tmp:
        copy=Path(tmp)/"edited.kicad_pcb"
        copy.write_text(content,encoding="utf8")
        edited=board.Board(dict(board=copy))
        info,gaps=boardedit._check(edited,clearance)
        after=board.solve(dict(config,board=copy,fields=True))
    windows=_windows(after,_positive(spec["window_mm"],"window"),_positive(spec["limit_A_mm2"],"limit"))
    warnings=before["warnings"]+after["warnings"]+[
        "Fixed plane fills. Use a simulation copy and verify CAD rules before manufacture.",
        "DC hotspot windows use element centroids and barrel averages. Refine the mesh before selecting 3D regions."]
    result=dict(headline=f"{len(windows)} DC review windows",windows=windows,window_count=len(windows),
                before_loss_W=before["loss_W"],after_loss_W=after["loss_W"],before_loads=before["loads"],
                after_loads=after["loads"],before_audit=audit,after_connectivity=info,gaps=gaps,
                warnings=warnings,assumptions=spec)
    if out:
        root=Path(out)
        root.mkdir(parents=True,exist_ok=True)
        if any((root/name).exists() and (root/name).samefile(path)
               for name in ("edited.kicad_pcb","report.html","windows.csv")):
            raise ValueError("Choose separate output directory")
        (root/"edited.kicad_pcb").write_text(content,encoding="utf8")
        with (root/"windows.csv").open("w",newline="",encoding="utf8") as stream:
            writer=csv.DictWriter(stream,"net layer x0_mm y0_mm x1_mm y1_mm peak_A_mm2 flagged_W samples".split())
            writer.writeheader()
            writer.writerows(windows)
        report.render(root/"report.html","PDN changes",result,[
            dict(name="Loss before and after edits",x=[0,1],xunit="revision",yunit="W",
                 lines={"Loss":[before["loss_W"],after["loss_W"]]})])
    return result
