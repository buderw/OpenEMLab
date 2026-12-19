import json
from pathlib import Path

import pytest
from emlab import buildup,routes


def case():
    return json.loads(Path("examples/buildup.json").read_text())


def test_buried_and_through(tmp_path):
    s=case()
    r=buildup.solve(s,tmp_path)
    assert r["press_rounds"]==2
    assert [x["after_round"] for x in r["drills"]]==[0,1,2]
    assert r["drills"][1]["depth_mm"]==pytest.approx(.852)
    assert r["failed_drills"]==0
    assert r["coupon"]["below_layers"][0]["er"]==4
    assert r["coupon"]["height_mm"]==.11
    s["file"]=str(tmp_path/"stackup.csv")
    assert buildup.solve(s)["sha256"]==r["sha256"]
    with pytest.raises(ValueError,match="separate"):
        buildup.solve(s,tmp_path)


def test_press_capacity_and_conflicts():
    s=case()
    s["max_inputs"]=2
    s["drills"][2]["max_aspect"]=1
    r=buildup.solve(s)
    assert r["press_rounds"]==3
    assert r["failed_drills"]==1
    s["drills"].append(dict(span=["L1","L3"],diameter_mm=.2,max_aspect=5))
    with pytest.raises(ValueError,match="Crossing"):
        buildup.solve(s)


def test_board_transfer(tmp_path):
    spec=dict(layers=[
        dict(source="Top",kind="copper",thickness_mm=.025),
        dict(source="Laminate",kind="core",thickness_mm=.23,er=4.35,tan_delta=.01),
        dict(source="Bottom",kind="copper",thickness_mm=.035)],
        board="examples/board_pair.kicad_pcb")
    orig=Path(spec["board"]).read_bytes()
    r=buildup.solve(spec,tmp_path)
    assert Path(spec["board"]).read_bytes()==orig
    assert r["press_rounds"]==0
    line=routes.extract(dict(board=str(tmp_path/"buildup.kicad_pcb"),nets=["DP+","DP-"],reference_net="GND"))
    assert line["height_mm"]==.23 and line["er"]==4.35
    assert line["length_mm"]==100
    with pytest.raises(ValueError,match="Copper layer order"):
        buildup.solve(dict(case(),board=spec["board"]))


def test_independent_panels():
    s=case()
    s.update(layers=buildup._read(s),drills=[],max_inputs=2)
    s.pop("file")
    r=buildup.solve(s)
    assert r["press_rounds"]==2
    assert r["presses"]==3
    s["layers"][1]["kind"]="core"
    with pytest.raises(ValueError,match="Crossing"):
        buildup.solve(s)
