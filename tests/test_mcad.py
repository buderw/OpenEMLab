import json
from pathlib import Path
import meshio
import numpy as np
import pytest
from emlab import mcad

pytest.importorskip("gmsh")


def example():
    return json.loads(Path("examples/mcad.json").read_text())


def test_step(tmp_path):
    s=example()
    r=mcad.solve(s,tmp_path)
    assert r["cad_volume_mm3"]==pytest.approx(576-3*np.pi*1.5**2)
    assert r["relative_volume_error"]<.005
    assert r["exposed_mm2"]==pytest.approx(552+4.5*np.pi,rel=.003)
    assert abs(r["balance_W"])<1e-8
    surface=meshio.read(tmp_path/"surface.vtu")
    vertices=surface.points[surface.cells_dict["triangle"]]
    assert np.linalg.det(vertices).sum()/6==pytest.approx(r["mesh_volume_mm3"])
    assert len(meshio.read(tmp_path/"assembly.vtu").cells_dict["tetra"])==r["tetrahedra"]
    assert mcad.solve(dict(s,refine=[]))["tetrahedra"]<r["tetrahedra"]


def test_iges():
    s=dict(example(),file="examples/mcad.iges")
    r=mcad.solve(s)
    assert r["mesh_volume_mm3"]==pytest.approx(576)
    assert r["exposed_mm2"]==pytest.approx(552)
    assert r["peak_C"]==pytest.approx(22+2/(55*.000552),abs=.2)


@pytest.mark.parametrize("bad",[dict(file="test.stl"),dict(pitch_mm=.001),
                                 dict(refine=[dict(center_mm=[0,0,0],pitch_mm=3,radius_mm=2)])])
def test_guard(bad):
    with pytest.raises(ValueError):
        mcad.solve(dict(example(),**bad))


def test_active_part(tmp_path):
    from types import SimpleNamespace
    from shutil import copyfile
    part=tmp_path/"example.sldprt"
    part.touch()
    cfg=example()
    source=cfg.pop("file")
    def save(path,version,options,data,advanced,errors,warnings):
        assert version==0 and options==1
        copyfile(source,path)
        return True
    doc=SimpleNamespace(GetPathName=lambda:str(part),Extension=SimpleNamespace(SaveAs3=save),
                        SelectionManager=SimpleNamespace(GetSelectedObjectCount2=lambda mark:0))
    app=SimpleNamespace(ActiveDoc=doc)
    result=mcad.active_part(app,part,cfg,tmp_path/"out",result_slot=lambda:SimpleNamespace(value=0))
    assert result["cad_volume_mm3"]==pytest.approx(576-3*np.pi*1.5**2)
    doc.SelectionManager.GetSelectedObjectCount2=lambda mark:1
    with pytest.raises(ValueError,match="Clear"):
        mcad.active_part(app,part,cfg,tmp_path/"other")
