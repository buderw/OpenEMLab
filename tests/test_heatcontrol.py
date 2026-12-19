import json
import math
from pathlib import Path

import pytest
from emlab import heatcontrol


def example():
    return json.loads(Path("examples/heatcontrol.json").read_text())


def single():
    return dict(example(),cells=[1,1],pitch_mm=1000,base_h_W_m2K=2,
                layers=[dict(thickness_mm=1000,k_W_mK=1,capacity_J_m3K=1)],
                sensors=[[0,0,0]],maps=[[],[dict(cell=[0,0,0],watts=10)]],
                bias=1,kp_per_K=0,ki_per_K_s=0,kd_s_K=0,dt_s=.001,steps=1000)


def test_rc_response():
    r = heatcontrol.solve(single())
    assert r["peak_C"]==pytest.approx(25+10*(1-math.exp(-1)),abs=.002)
    assert abs(r["energy_error_J"])<1e-10


def test_hysteresis():
    s = dict(single(),initial_C=40,trip_C=33,reset_C=29,target_C=28,steps=5000)
    r = heatcontrol.solve(s)
    assert r["trip_count"]>=2
    assert min(r["steps_per_map"])>0


def test_example(tmp_path):
    r = heatcontrol.solve(example(),tmp_path)
    assert 65<r["peak_C"]<85
    assert sum(c>0 for c in r["steps_per_map"])>=3
    assert abs(r["energy_error_J"])<1e-10
    assert len((tmp_path/"transient.csv").read_text().splitlines())==501
    assert (tmp_path/"report.html").exists()


@pytest.mark.parametrize("key,value",[("sensors",[]),("sensors",[[2,2,3]]),("trip_C",50),
                                      ("maps",[[],[]]),("dt_s",0)])
def test_reject(key,value):
    with pytest.raises(ValueError):
        heatcontrol.solve(dict(example(),**{key:value}))
