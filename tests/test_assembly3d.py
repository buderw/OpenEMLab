from pathlib import Path
import json
import meshio
import numpy as np
import pytest
from emlab.assembly3d import solve


def example():
    return json.loads(Path("examples/assembly3d.json").read_text())


def test_assembly(tmp_path):
    r=solve(example(),tmp_path)
    assert abs(r["balance_W"])<1e-9
    assert r["power_W"]==pytest.approx(.5)
    assert r["parts"]["J2"]["size_mm"]==pytest.approx([8,4,4])
    assert r["parts"]["Sink"]["volume_mm3"]==pytest.approx(18*12*3)
    assert r["parts"]["Sink"]["origin_mm"]==[6,6,5.6]
    assert r["exposed_mm2"]==pytest.approx(4248)
    mesh=meshio.read(tmp_path/"assembly.vtu")
    assert set(mesh.cell_data["part_id"][0])==set(range(4))
    assert min(mesh.point_data["temperature_C"])>24
    t=mesh.cells[0].data
    assert np.min(np.linalg.det(mesh.points[t[:,1:]]-mesh.points[t[:,0,None]]))>0
    assert len(t)==r["tetrahedra"]


def test_fab_offset(tmp_path):
    s=example()
    board=tmp_path/"fab.kicad_pcb"
    board.write_text(Path(s["board"]).read_text().replace("(at 111 10 90)",
        '(at 111 10 90) (fp_rect (start -2 -2) (end 2 6) (layer "F.Fab"))'))
    s["board"]=str(board)
    s["components"]["J2"]={"height_mm":2,"k_W_mK":2}
    assert solve(s)["parts"]["J2"]["origin_mm"]==[109,8,1.6]


def test_isothermal_limit():
    s=example()
    s.update(components={},solids=[],edits={},substrate={"power_W":1,"k_W_mK":1e5})
    r=solve(s)
    mean=24+1/(12*3508e-6)
    assert r["peak_C"]==pytest.approx(mean,abs=.01)


def test_refinement():
    s=example()
    coarse=solve(s)
    s["components"]["J1"]["pitch_mm"]=1
    fine=solve(s)
    assert fine["tetrahedra"]>coarse["tetrahedra"]
    assert fine["exposed_mm2"]==pytest.approx(coarse["exposed_mm2"])
    assert abs(fine["balance_W"])<1e-8


@pytest.mark.parametrize("edits",[
    {"Sink":{"move_mm":[0,0,-1]}},{"Sink":{"size_mm":[1,0,2]}},
    {"NoPart":{}},{"PCB":{"move_mm":[1,0,0]}}])
def test_reject(edits):
    with pytest.raises(ValueError):
        solve(dict(example(),edits=edits))
