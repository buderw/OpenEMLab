import csv
from copy import deepcopy
import json
from pathlib import Path

import numpy as np
import pytest
from emlab import correlation


def sample():
    return json.loads(Path("examples/correlation.json").read_text())


def test_grid_delay_and_gate(tmp_path):
    s=sample()
    r=correlation.solve(s,tmp_path)
    assert r["within_targets"] and not r["measured_holdouts"]
    html=(tmp_path/"report.html").read_text(encoding="utf8")
    assert "Acceptance checks" in html and "Reference" in html and "Simulation" in html
    case=r["cases"]["Synthetic lane"]
    assert case["samples"]==17
    scores=case["scores"]
    assert scores["SDD11"]["peak"]==pytest.approx(.02)
    assert scores["phase_deg"]["peak"]==pytest.approx(2.88)
    assert scores["delay_ps"]["rms"]==pytest.approx(2)
    assert scores["insertion_dB"]["peak"]==pytest.approx(20*np.log10(.8/.79))
    assert scores["SDD21"]["peak"]==pytest.approx(abs(.8-.79*np.exp(-2j*np.pi*4e9*2e-12)))
    with (tmp_path/"correlation.csv").open() as stream:
        rows=list(csv.DictReader(stream))
    assert rows[-1]["error_delay_ps"]==""
    assert float(rows[-2]["delay_stop_hz"])==4e9
    assert float(rows[-1]["error_phase_deg"])==pytest.approx(-2.88)
    assert float(rows[0]["error_delay_ps"])==pytest.approx(2)
    s["limits"]["delay_ps"]=1
    assert not correlation.solve(s)["within_targets"]


@pytest.mark.parametrize("key,value,error",[
    ("band_hz",[0,6e9],"cover"),
    ("max_delay_ps",1000,"aliases"),
    ("max_delay_ps",50,"Observed"),
    ("limits",{},"seven")])
def test_invalid(key,value,error):
    with pytest.raises(ValueError,match=error):
        correlation.solve(dict(sample(),**{key:value}))


def test_reversal():
    s=sample()
    s["cases"][0]["simulation"]["order"]=[1,2,4,3]
    result=correlation.solve(s)
    assert not result["within_targets"]
    assert result["cases"]["Synthetic lane"]["scores"]["phase_deg"]["peak"]>175


def test_holdout_leakage(tmp_path):
    s=sample()
    c=deepcopy(s["cases"][0])
    c.update(name="dev",role="development",coupon="Other")
    copied=tmp_path/"copy.s4p"
    copied.write_bytes(Path(c["reference"]["file"]).read_bytes())
    c["reference"]["file"]=str(copied)
    s["cases"].append(c)
    with pytest.raises(ValueError,match="separate"):
        correlation.solve(s)
    s["cases"].pop(0)
    with pytest.raises(ValueError,match="holdout"):
        correlation.solve(s)


def test_null(tmp_path):
    s=sample()
    p=tmp_path/"null.s4p"
    from emlab import network
    network.write(p,[0,2e9,4e9],np.zeros((3,4,4),complex),50)
    s["max_delay_ps"]=110
    s["cases"][0]["simulation"]["file"]=str(p)
    with pytest.raises(ValueError,match="Transmission"):
        correlation.solve(s)
