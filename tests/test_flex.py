from pathlib import Path
import json
import numpy as np
import pytest
from emlab import flex


def strip():
    return dict(tip_force_N=[0,0],regions=[dict(name="A",length_mm=10,width_mm=12,segments=80,
                layers=[dict(name="L",thickness_mm=1,E_GPa=1,limit_percent=2)])])


def test_circle_and_strain(tmp_path):
    spec=strip()
    spec["tip_moment_Nmm"]=100
    r=flex.solve(spec,tmp_path)
    assert r["tip_deg"]==pytest.approx(np.rad2deg(1))
    assert r["tip_x_mm"]==pytest.approx(10*np.sin(1),rel=1e-5)
    assert r["tip_y_mm"]==pytest.approx(10*(1-np.cos(1)),rel=1e-5)
    assert r["peak_percent"]==pytest.approx(5)
    assert r["violations"]==1
    assert (tmp_path/"sweep.csv").is_file()


def test_cantilever_small_force():
    s=dict(strip(),tip_force_N=[0,.001])
    r=flex.solve(s)
    assert r["tip_y_mm"]==pytest.approx(.001*10**3/(3*1000),rel=.0001)


def test_piecewise_and_refinement():
    s=json.loads(Path("examples/flex.json").read_text())
    r=flex.solve(s)
    assert r["regions"]["Flex"]["EI_Nmm2"]<r["regions"]["End"]["EI_Nmm2"]
    assert .08<r["regions"]["Flex"]["neutral_mm"]<.098
    for region in s["regions"]:
        region["segments"]*=2
    fine=flex.solve(s)
    assert fine["tip_y_mm"]==pytest.approx(r["tip_y_mm"],rel=.001)
    assert fine["peak_percent"]>=r["peak_percent"]


def test_piecewise_moment():
    s=strip()
    s["regions"].append(dict(s["regions"][0],name="B",width_mm=24))
    r=flex.solve(dict(s,tip_moment_Nmm=50))
    assert r["tip_deg"]==pytest.approx(np.rad2deg(.75))


def test_buckling_guard():
    with pytest.raises(ValueError,match="Unstable"):
        flex.solve(dict(strip(),tip_force_N=[-30,0]))


def test_invalid():
    with pytest.raises(ValueError):
        flex.solve(dict(strip(),tip_force_N=[0,np.nan]))
