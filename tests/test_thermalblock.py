import json
from pathlib import Path

import meshio
import numpy as np
import pytest
from emlab import thermalblock,assembly3d


def sample():
    return json.loads(Path("examples/thermalblock.json").read_text())


def test_condensation(tmp_path):
    spec=sample()
    result=thermalblock.solve(spec,tmp_path)
    file=tmp_path/"thermal_block.json"
    assert set(json.loads(file.read_text()))=={"format","ports","film_W_m2K","R_K_W"}
    assert "J1" not in file.read_text()
    assert thermalblock.solve(dict(file=str(file),cases=spec["cases"]))["terminal_C"]==result["terminal_C"]
    cfg=spec["assembly"]
    cfg["ambient_C"]=25
    cfg["components"]["J1"]["power_W"]=.25
    cfg["components"]["J2"]["power_W"]=.75
    ref=assembly3d.solve(cfg,tmp_path)
    mesh=meshio.read(tmp_path/"assembly.vtu")
    for name,part in spec["ports"].items():
        t=mesh.cells[0].data[mesh.cell_data["part_id"][0]==ref["parts"][part]["id"]]
        volume=np.abs(np.linalg.det(mesh.points[t[:,1:]]-mesh.points[t[:,0,None]]))
        average=np.average(mesh.point_data["temperature_C"][t].mean(axis=1),weights=volume)
        assert average==pytest.approx(result["terminal_C"][name][1])


def test_invalid(tmp_path):
    s=sample()
    s["assembly"]["components"]["J1"]["power_W"]=1
    with pytest.raises(ValueError):
        thermalblock.solve(s)
    path=tmp_path/"bad.json"
    data=dict(format=thermalblock.FORMAT,ports=["Left","Right"],R_K_W=[[1,2],[2,1]],film_W_m2K=12)
    path.write_text(json.dumps(data))
    with pytest.raises(ValueError,match="positive definite"):
        thermalblock.solve(dict(file=str(path),cases=s["cases"]))
