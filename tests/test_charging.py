import json
import math
from pathlib import Path

import pytest
from emlab import charging


def single():
    s = json.loads(Path("examples/charging.json").read_text())
    s["nodes"] = s["nodes"][:1]
    s["paths"] = s["paths"][:1]
    s["injection"] = [dict(step=0, current_A={"Face":1e-6})]
    return s


def test_rc_charge():
    s = single()
    r = charging.solve(s)
    expected = 10*(1-math.exp(-.2))
    assert r["final_V"]["Face"] == pytest.approx(expected, rel=5e-5)
    assert r["final_C"]["Face"] == pytest.approx(expected*1e-9, rel=5e-5)
    assert r["charge_error_C"] < 1e-19
    assert r["energy_error_J"] < 1e-19


def test_coupled_discharge(tmp_path):
    s = json.loads(Path("examples/charging.json").read_text())
    r = charging.solve(s, tmp_path)
    assert r["paths"]["External"]["starts"] > 1
    assert r["paths"]["Base"]["starts"] == 1
    assert r["paths"]["Coating"]["starts"] == 0
    assert r["charge_error_C"] < 1e-17
    assert abs(r["energy_error_J"]) < 1e-15
    assert (tmp_path/"report.html").is_file()
    assert len((tmp_path/"transient.csv").read_text().splitlines()) == s["steps"]+2


def test_thermal_derating(tmp_path):
    path = tmp_path/"summary.json"
    path.write_text(json.dumps(dict(thermal=dict(steady_peak_C=75))))
    s = single()
    s["temperature_C"] = {"file":str(path)}
    s["paths"][0]["strength_per_K"] = -.01
    s["nodes"][0]["initial_V"] = -45
    r = charging.solve(s)
    p = r["paths"]["External"]
    assert p["trigger_V"] == pytest.approx(37.5)
    assert p["first_s"] == 0
    assert p["arc_J"] > 0
    assert abs(r["final_V"]["Face"]) < 17


@pytest.mark.parametrize("key,value",[("step_s",0),("steps",1.5),("temperature_C",-300),("injection",[])])
def test_invalid(key,value):
    with pytest.raises(ValueError):
        charging.solve(dict(single(), **{key:value}))


def test_floating():
    s = json.loads(Path("examples/charging.json").read_text())
    s["paths"] = s["paths"][1:2]
    with pytest.raises(ValueError, match="floating"):
        charging.solve(s)
