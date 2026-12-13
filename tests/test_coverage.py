import json
from pathlib import Path
import meshio
import numpy as np
import pytest
from emlab import solid,solid_view
from emlab.board import Board
from emlab.audit import _arc_mm


@pytest.mark.parametrize("mid,end,expected",[((0,1),(-1,0),np.pi),((0,-1),(0,1),1.5*np.pi)])
def test_curved_flight_length(mid,end,expected):
    row=["arc",["start",1,0],["mid",*mid],["end",*end]]
    assert _arc_mm(row)==pytest.approx(expected)


def test_mesh_all_named_copper(tmp_path):
    spec=json.loads(Path("examples/all_copper.json").read_text())
    result=solid.solve(dict(spec,mesh_mm=2),tmp_path)
    assert result["inventory"]["meshed_nets"]==["DP+","DP-","GND"]
    assert result["inventory"]["excluded_nets"]==[]
    assert result["inventory"]["unmodeled"]=={}
    layers=result["mesh"]["layers"]
    assert layers["In1.Cu"]["z_mm"]==pytest.approx(.2065)
    assert layers["In2.Cu"]["z_mm"]==pytest.approx(.3445)
    grid=meshio.read(tmp_path/"solid.vtu")
    assert "voltage_V" not in grid.point_data
    assert len(np.unique(grid.cell_data_dict["region_id"]["tetra"]))==4
    solid_view.render(result,tmp_path)
    assert result["mesh"]["viewer_triangles"]>0
    assert "__MESH__" not in (tmp_path/"report.html").read_text(encoding="utf8")
    with pytest.raises(ValueError,match="source"):
        solid.solve(dict(spec,source={}))


def test_extra_arc_and_copper_graphic(tmp_path):
    settings=json.loads(Path("examples/board_loop.json").read_text())
    pcb=Path(settings["board"]).read_text().strip()[:-1]+"""
      (net 3 "SENSE")
      (arc (start 20 6) (mid 21 5) (end 22 6) (width 0.2) (layer "F.Cu") (net 3))
      (gr_line (start 20 7) (end 21 7) (layer "F.Cu") (width 0.1)))"""
    board=tmp_path/"arc.kicad_pcb"
    board.write_text(pcb)
    spec=dict(settings,board=str(board),mesh_mm=2)
    profile=Board(spec).build({"SENSE"}).copper["SENSE","F.Cu"]
    assert profile.area==pytest.approx(np.pi*(.2+.01),rel=.003)
    assert profile.bounds[1]==pytest.approx(4.9,abs=.002)
    filtered=solid.solve(spec)
    assert filtered["inventory"]["excluded_nets"]==["SENSE"]
    assert filtered["inventory"]["unmodeled"]=={"gr_line":1}
    complete=solid.solve(dict(spec,all_nets=True))
    assert complete["inventory"]["excluded_nets"]==[]
    assert complete["mesh"]["conductor_components"]==3
    assert complete["load_V"]==pytest.approx(filtered["load_V"],abs=2e-6)
