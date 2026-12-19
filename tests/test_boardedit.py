"""Board authoring, copy-on-write and geometric guards."""
import json
from pathlib import Path

import pytest

from emlab import boardedit
from emlab.board import Board


def example():
    return json.loads(Path("examples/boardedit.json").read_text())


def test_frames_lands_measurements(tmp_path):
    spec=example()
    r=boardedit.solve(spec,tmp_path)
    assert boardedit.point([1,-2],dict(origin_mm=[8,9],angle_deg=90))==[10,10]
    assert r["straight_length_mm"]==pytest.approx(48)
    assert sorted(x["gap_mm"] for x in r["gaps"])==pytest.approx([.3,.35])
    b=Board(dict(board=tmp_path/"edited.kicad_pcb")).build({"LINK_P","LINK_N"})
    assert b.barrels[1].center==pytest.approx([14,7.1])
    assert b.barrels[0].land_layers==["F.Cu","B.Cu"]
    assert b.barrels[1].pad_diameters_mm["B.Cu"]==.8
    assert b.thickness["In1.Cu"]==.018
    assert not r["connectivity"]["split_nets"]
    page=(tmp_path/"report.html").read_text()
    assert "Snap ruler" in page and 'aria-label="via1"' in page
    assert "Segment 4 end" in page and "dot.onclick=pick" in page
    assert b.digest==r["connectivity"]["sha256"]


def test_copy_on_write(tmp_path):
    p=tmp_path/"input.kicad_pcb"
    src=Path("examples/board_pair.kicad_pcb").read_bytes()
    p.write_bytes(src)
    spec=dict(board=str(p),operations=[dict(op="segment",id=1,start_mm=[9,10],width_mm=.25)])
    r=boardedit.solve(spec,tmp_path)
    assert r["straight_delta_mm"]==pytest.approx(1)
    assert p.read_bytes()==src
    out=tmp_path/"edited.kicad_pcb"
    data=out.read_bytes()
    with pytest.raises(ValueError,match="overwrite"):
        boardedit.solve(dict(spec,board=str(out)),tmp_path)
    assert out.read_bytes()==data
    with pytest.raises(ValueError,match="Short"):
        boardedit.solve(dict(spec,operations=[dict(op="segment",id=1,width_mm=1)]),tmp_path)
    assert out.read_bytes()==data


@pytest.mark.parametrize("op,match",[
    (dict(op="segment",id=1,end_mm=[10,6]),"Split net"),
    (dict(op="segment",id=1,start_mm=[-1,6]),"outside"),
    (dict(op="padstack",id=2,lands_mm={"F.Cu":.5}),"complete"),
    (dict(op="padstack",id=2,drill_mm=.95),"drill"),
    (dict(op="segment",id=0,width_mm=.3),"one-based"),
    (dict(op="segment",id=1,width_mm=.3,frame="invalid"),"frame"),
    (dict(op="via",net="Invalid",at_mm=[8,8]),"declared"),
])
def test_guard(tmp_path,op,match):
    spec=example()
    spec["operations"].append(op)
    with pytest.raises(ValueError,match=match):
        boardedit.solve(spec,tmp_path)
    assert not (tmp_path/"edited.kicad_pcb").exists()


def test_clearance_and_names(tmp_path):
    with pytest.raises(ValueError,match="clearance"):
        boardedit.solve(dict(example(),clearance_mm=.31))
    spec=example()
    spec["create"]["nets"][0]="<sample>"
    for op in spec["operations"]:
        if op.get("net")=="LINK_P":
            op["net"]="<sample>"
    boardedit.solve(spec,tmp_path)
    page=(tmp_path/"report.html").read_text()
    assert "&lt;sample&gt;" in page and "<sample>" not in page
