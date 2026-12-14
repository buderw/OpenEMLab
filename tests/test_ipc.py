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
