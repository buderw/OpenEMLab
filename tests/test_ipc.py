import csv
import json
from pathlib import Path

import pytest
import shapely as sh

from emlab import ipc,routes,solid
from emlab.board import Board


def sample():
    return json.loads(Path("examples/ipc.json").read_text())


def test_import_and_geometry(tmp_path):
    result=ipc.solve(sample(),tmp_path)
    assert result["layer_count"]==2 and result["net_count"]==3
    assert result["max_area_error_mm2"]<1e-8
    with (tmp_path/"stackup.csv").open() as f:
        rows=list(csv.DictReader(f))
    assert [r["layer"] for r in rows]==["F.Cu","dielectric 1","B.Cu"]
    assert float(rows[1]["thickness_mm"])==.1
    path=str(tmp_path/"imported.kicad_pcb")
    board=Board(dict(board=path)).build({"GND"})
    plane=board.copper["GND","B.Cu"]
    assert plane.area==pytest.approx(259)
    assert not plane.covers(sh.Point(14,2.5))
    pair=routes.extract(dict(board=path,nets=["DP+","DP-"],reference_net="GND"))
    assert pair["length_mm"]==26 and pair["gap_mm"]==pytest.approx(.18)
    assert pair["below_layers"][0]["er"]==4.05
    model=solid.solve(dict(board=path,mesh_only=True,mesh_mm=1.))
    assert model["inventory"]["meshed_nets"]==["DP+","DP-","GND"]
    assert model["mesh"]["tetrahedra"]>100


def edit(tmp_path,before,after):
    spec=sample()
    text=Path(spec["file"]).read_text()
    assert before in text
    path=tmp_path/"edit.xml"
    path.write_text(text.replace(before,after))
    return dict(spec,file=str(path))


def test_dictionary_units(tmp_path):
    spec=edit(tmp_path,'DictionaryLineDesc units="MILLIMETER"','DictionaryLineDesc units="MICRON"')
    p=Path(spec["file"])
    p.write_text(p.read_text().replace('lineWidth="0.22"','lineWidth="220"'))
    assert ipc.solve(spec)["copper_area_mm2"]==pytest.approx(ipc.solve(sample())["copper_area_mm2"])


@pytest.mark.parametrize("old,new,error",[
    ('revision="C"','revision="B"',"revision"),
    ('<Step name','<Step name="repeat"><Datum x="0" y="0"/></Step><Step name',"one Step"),
    ('<Datum','<Component/><Datum',"Component"),
    ('<Features><Line','<Features><Xform/><Line',"Xform"),
    ('<Set net="GND">','<Set net="GND"><Pad/>',"Pad"),
    ('polarity="POSITIVE"','polarity="NEGATIVE"',"positive"),
    ('layerRef="TOP"','layerRef="BAD"',"unknown layer"),
    ('overallThickness="0.17"','overallThickness="1"',"thickness"),
    ('startY="-5.2"','startY="-4.8"',"Short"),
    ('endX="28"','endX="31"',"outside"),
    ('<IPC-2581','<!DOCTYPE test><IPC-2581',"DTD")
])
def test_rejections(tmp_path,old,new,error):
    with pytest.raises(ValueError,match=error):
        ipc.solve(edit(tmp_path,old,new),tmp_path)
    assert not (tmp_path/"imported.kicad_pcb").exists()


def via_sample(tmp_path,*edits):
    spec=json.loads(Path("examples/ipc_vias.json").read_text())
    text=Path(spec["file"]).read_text()
    for old,new in edits:
        assert old in text
        text=text.replace(old,new)
    path=tmp_path/"vias.xml"
    path.write_text(text)
    return dict(spec,file=str(path))


def test_ipc_component_dc(tmp_path):
    from emlab import board
    result=ipc.solve(via_sample(tmp_path),tmp_path)
    assert result["component_count"]==2
    assert result["smd_count"]==4
    assert result["via_count"]==2
    assert result["nonplated_count"]==1
    assert result["max_area_error_mm2"]<1e-5
    path=str(tmp_path/"imported.kicad_pcb")
    pcb=Board(dict(board=path)).build({"GND","VDD"})
    assert pcb.pad_net("J2.1")=="VDD"
    assert pcb.contacts["J1.1"][1].bounds==pytest.approx((1.4,2.2,2.6,3.8))
    assert len(pcb.barrels)==2 and len(pcb.holes["B.Cu"])==3
    spec=json.loads(Path("examples/ipc_vias_dc.json").read_text())
    dc=board.solve(dict(spec,board=path))
    assert dc["drop_V"]==pytest.approx(.24085,rel=.001)
    assert dc["checks"]["relative_kcl"]<1e-6
    model=solid.solve(dict(board=path,mesh_only=True,mesh_mm=.4,plating_mm=.025))
    assert sum(r["kind"]=="barrel" for r in model["mesh"]["regions"])==2
    assert model["mesh"]["max_relative_volume_error"]<1e-5


def test_ipc_plated_pin(tmp_path):
    spec=via_sample(tmp_path,('platingStatus="VIA"','platingStatus="PLATED"'),
        ('padUsage="VIA"','padUsage="TERMINATION"'),
        ('y="-3"/><StandardPrimitiveRef id="via"/></Pad>', 'y="-3"/><StandardPrimitiveRef id="via"/><PinRef componentRef="J1" pin="3"/></Pad>'),
        ('y="-7"/><StandardPrimitiveRef id="via"/></Pad>', 'y="-7"/><StandardPrimitiveRef id="via"/><PinRef componentRef="J1" pin="4"/></Pad>'))
    result=ipc.solve(spec,tmp_path)
    assert result["through_pad_count"]==2
    assert result["pins"]["J1.3"]["layers"]==["F.Cu","B.Cu"]


def test_ipc_arc(tmp_path):
    spec=edit(tmp_path,'<Set net="DP+">','<Set net="CURVE"><Features>\n        <Arc startX="1" startY="-2" endX="2" endY="-1" centerX="2" centerY="-2" clockwise="true">\n        <LineDescRef id="trace"/></Arc></Features></Set><Set net="DP+">')
    ipc.solve(spec,tmp_path)
    poly=Board(dict(board=tmp_path/"imported.kicad_pcb")).build({"CURVE"}).copper["CURVE","F.Cu"]
    assert poly.area==pytest.approx(.22*1.5708+.038,rel=.003)
    assert poly.covers(sh.Point(1.293,1.293))


@pytest.mark.parametrize("old,new,error",[
    ('<LogicalNet name="VDD">','<LogicalNet name="SIG">',"Logical"),
    ('id="via"><Circle diameter="900"','id="via"><Circle diameter="320"',"annulus"),
    ('name="V1" diameter="0.4"','name="V1" diameter="0.3"',"padstack"),
    ('name="V1" diameter="0.4"','name="V1" type="SLOT" diameter="0.4"',"unsupported"),
    ('<Set net="VDD"><Hole','<Set net="GND"><Hole',"net"),
    ('x="15" y="-3"/></Set>', 'x="17" y="-3"/></Set>',"span"),
    ('rotation="90"','rotation="90" mirror="true"',"rotation"),
])
def test_ipc_via_rejected(tmp_path,old,new,error):
    with pytest.raises(ValueError,match=error):
        ipc.solve(via_sample(tmp_path,(old,new)),tmp_path)
    assert not (tmp_path/"imported.kicad_pcb").exists()
