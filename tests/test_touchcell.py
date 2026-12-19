import json
from pathlib import Path
import numpy as np
import pytest
from emlab.touchcell import solve,_exterior,EPS0


def example():
    return json.loads(Path("examples/touchcell.json").read_text())


def test_plate_limit():
    s=example()
    s.update(strips={"Full":[0,12]},finger_mm=[0,12])
    r=solve(s)
    scale=EPS0*.012*.09*1e12
    assert r["bare_pF"][0][0]==pytest.approx(scale*3.8/.0008)
    assert r["delta_pF"][0][0]==pytest.approx(scale*4.8/.0005)
    assert r["finger_coupling_pF"][0]==pytest.approx(scale*4.8/.0005)


def test_exterior_mode():
    x=np.linspace(0,5,101)
    v=np.cos(np.pi*x/5)
    A=_exterior(x,600)
    assert abs(A.sum())<1e-11
    assert v@A@v==pytest.approx(np.pi/2,rel=.0003)


def test_cell(tmp_path):
    r=solve(example(),tmp_path)
    assert r["reciprocity_error_pF"]<1e-10
    assert np.linalg.eigvalsh(r["delta_pF"]).min()>0
    assert r["bare_pF"][0][1]<r["touched_pF"][0][1]<0
    assert r["delta_pF"][0][0]==pytest.approx(r["delta_pF"][2][2])
    assert r["max_self_change_pF"]==r["delta_pF"][1][1]
    assert (tmp_path/"matrices.csv").exists()


@pytest.mark.parametrize("change",[dict(strips={"a":[1,3],"b":[3,4]}),dict(modes=0),dict(finger_mm=[-1,4])])
def test_reject(change):
    with pytest.raises(ValueError):
        solve(dict(example(),**change))
