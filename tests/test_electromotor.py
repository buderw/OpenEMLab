from pathlib import Path
import json
import numpy as np
import pytest
from scipy.linalg import expm
from emlab.electromotor import characterize,solve


def example():
    return json.loads(Path("examples/electromotor.json").read_text())


def test_model():
    fit=characterize(example()["switch_samples"],55)
    assert fit["on_ohm"]==pytest.approx(.013)
    assert fit["slope_ohm_K"]==pytest.approx(.0001)
    assert fit["fit_rms_V"]<1e-12


def test_machine(tmp_path):
    r=solve(example(),tmp_path)
    assert r["torque_constant_Nm_A"]==pytest.approx(np.pi*.025*.05*.6*80/2)
    assert abs(r["energy_error_J"])<1e-10
    assert r["source_J"]>r["winding_J"]>r["bridge_J"]>0
    assert (tmp_path/"report.html").is_file()
    rows=np.loadtxt(tmp_path/"transient.csv",delimiter=",",skiprows=1)
    assert rows.shape==(3001,6)
    assert np.min(rows[2200:,1])<0


def test_step_converges():
    s=example()
    s["drive"]=[dict(steps=100,voltage_V=12,load_Nm=.2)]
    k=np.pi*.025*.05*.6*80/2
    system=[[-.476/.002,-k/.002,6000],[k/.0004,-.001/.0004,-500],[0,0,0]]
    expected=expm(np.array(system)*.01)[:2,2]
    errors=[]
    for count in (100,200,400):
        s["drive"][0]["steps"]=count
        s["step_s"]=.01/count
        r=solve(s)
        errors.append(np.linalg.norm(expected-[r["final_A"],r["final_rad_s"]]))
    assert errors[0]/errors[2]==pytest.approx(16,rel=.001)


def test_regeneration():
    s=example()
    s.update(initial_rad_s=180,drive=[dict(steps=50,voltage_V=5,load_Nm=0)])
    r=solve(s)
    assert r["source_J"]<0
    assert r["final_rad_s"]<180
    assert r["final_A"]<0


@pytest.mark.parametrize("k,v",[("switch_samples",[[25,1,.1]]*3),("switch_C",95),
                                ("pole_pairs",2.5),("inductance_H",0),("drive",[])])
def test_invalid(k,v):
    with pytest.raises(ValueError):
        solve({**example(),k:v})
