"""A two-terminal rail schematic shared by the layout and circuit solvers."""
from copy import deepcopy
from pathlib import Path
from tempfile import TemporaryDirectory
import re

import sexpdata as sx

from . import board,boardedit,circuit,report
from .boardedit import _row
from .materials import _number


def _evaluate(spec,folder):
    source,load=spec["source"],spec["load"]
    nodes=source["nets"]
    if (not isinstance(nodes,list) or len(nodes)!=2 or nodes[0]==nodes[1] or
            any(not isinstance(n,str) or not re.fullmatch("[A-Za-z][A-Za-z0-9_]*",n) for n in nodes)
            or load["nets"]!=nodes):
        raise ValueError("Supply and load must share two ordered distinct net names.")
    if not re.fullmatch("V[0-9]+",source["ref"]) or not re.fullmatch("R[0-9]+",load["ref"]):
        raise ValueError("Use V and R device designators followed by digits.")
    v=_number(source,"voltage_V",minimum=1e-6)
    r=_number(load,"resistance_ohm",minimum=1e-9)
    length=_number(spec,"length_mm",minimum=3,maximum=500)
    spacing=_number(spec,"pitch_mm",minimum=1.2,maximum=50)
    foil=_number(spec,"foil_mm",minimum=.001,maximum=.5)
    mesh=_number(spec,"mesh_mm",minimum=.01,maximum=1)
    widths=[_number(spec["widths_mm"],n,minimum=.05,maximum=spacing-.1) for n in nodes]
    if length*sum(widths)/mesh**2>80000:
        raise ValueError("Reduce board mesh size.")
    margin=spacing+1
    root=boardedit._blank(dict(size_mm=[length+2*margin,spacing+2*margin],nets=nodes,
        foil_mm=[foil,foil],dielectrics=[dict(thickness_mm=1,er=4,tan_delta=.01)]))
    for device,x in [(source,margin),(load,margin+length)]:
        fp=_row("footprint","OpenEMLab:TwoPin",_row("layer","F.Cu"),_row("at",x,margin),
                _row("property","Reference",device["ref"],_row("at",0,-1),_row("layer","F.Cu"),sx.Symbol("hide")))
        for i,name in enumerate(nodes):
            fp.append(_row("pad",str(i+1),sx.Symbol("smd"),sx.Symbol("rect"),
                           _row("at",0,i*spacing),_row("size",1,1),_row("layers","F.Cu"),_row("net",i+1,name)))
        root.append(fp)
    for i,width in enumerate(widths):
        y=margin+i*spacing
        root.append(_row("segment",_row("start",margin,y),_row("end",margin+length,y),
                         _row("width",width),_row("layer","F.Cu"),_row("net",i+1)))
    path=folder/"design.kicad_pcb"
    path.write_text(sx.dumps(root)+"\n",encoding="utf8")
    model=board.Board(dict(board=path))
    boardedit._check(model,.09)
    def pins(device):
        return dict(positive=device["ref"]+".1",negative=device["ref"]+".2")
    def extract(current):
        return board.solve(dict(board=path,mesh_mm=mesh,rho_ohm_m=1.724e-8,
                                source=dict(pins(source),voltage_V=v),
                                loads=[dict(pins(load),name=load["ref"],current_A=current)]))
    test=extract(1.)
    resistance=test["loop_ohm"]
    devices=[f'{source["ref"]} src 0 DC {v:.16g}',f'Rloop src out {resistance:.16g}',
             f'{load["ref"]} out 0 {r:.16g}']
    value=circuit.solve(dict(devices=devices,probe=["out","0"]),folder)["dc_output_V"]
    response=extract(value/r)
    error=abs(v-response["drop_V"]-value)
    if error>1e-7*max(1,v):
        raise ValueError("Circuit and field voltage disagree.")
    return dict(loop_ohm=resistance,load_V=value,loss_W=response["loss_W"],error_V=error,
                widths_mm=deepcopy(spec["widths_mm"]),length_mm=length,foil_mm=foil,
                warnings=response["warnings"])


class Design:
    """Interactive edits commit only after both solves succeed."""
    def __init__(self,spec):
        self._history=[]
        self._apply(deepcopy(spec))

    def _apply(self,settings):
        with TemporaryDirectory() as d:
            path=Path(d)
            result=_evaluate(settings,path)
            files={name:(path/name).read_bytes() for name in ["design.kicad_pcb","circuit.cir"]}
        self._history.append((settings,result,files))
        return deepcopy(result)

    def change(self,**edits):
        if not edits or set(edits)-{"length_mm","pitch_mm","widths_mm","foil_mm","mesh_mm"}:
            raise ValueError("Choose a supported geometry or mesh change.")
        return self._apply(dict(self._history[-1][0],**deepcopy(edits)))

    def undo(self):
        if len(self._history)==1:
            raise ValueError("Already at initial design.")
        self._history.pop()
        return deepcopy(self._history[-1][1])

    def export(self,out=None):
        settings,last,files=self._history[-1]
        rows=[entry[1] for entry in self._history]
        result=dict(last,headline=f'{last["load_V"]:.6g} V at load',history=deepcopy(rows),assumptions=deepcopy(settings))
        result["warnings"]=list(last["warnings"])+["Two straight traces and ideal 1 mm square pads. DC loop only. No return-plane or AC coupling model."]
        if out:
            out=Path(out)
            out.mkdir(exist_ok=True,parents=True)
            for name,data in files.items():
                (out/name).write_bytes(data)
            charts=[dict(name="Loaded voltage",x=list(range(len(rows))),xunit="revision",yunit="V",
                         lines={"Load":[row["load_V"] for row in rows]})] if len(rows)>1 else []
            report.render(out/"report.html","Schematic and routing",result,charts)
        return deepcopy(result)


def solve(spec,out=None):
    base=dict(spec)
    changes=base.pop("changes",[])
    if len(changes)>24:
        raise ValueError("Use at most 24 revisions.")
    design=Design(base)
    for patch in changes:
        design.change(**patch)
    return design.export(out)
