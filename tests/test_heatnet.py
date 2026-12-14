"""Compact thermal checks against isolated thermal circuits and energy laws."""
from pathlib import Path
import csv
import json
import math
import numpy as np
import pytest
from emlab.heatnet import solve


def single(**node):
    return dict(ambient_C=20,nodes={"Die":node},
                modes=[dict(name="Test",power_W={"Die":10})])


def test_thermal_chain_with_temperature_limits():
    spec=single(limit_C=50)
    spec["nodes"]["Board"]=dict(ambient_K_W=2)
    spec["links"]=[dict(a="Board",b="Die",resistance_K_W=1.5)]
    r=solve(spec)
    assert r["node_peaks_C"]==pytest.approx(dict(Die=55,Board=40))
    assert r["sensor_priority"]==["Die","Board"]
    assert r["limit_margin_K"]==pytest.approx({"Die":-5})
    assert r["exceeded_limits"]==1


def test_transient_and_refinement(tmp_path):
    spec=dict(single(capacity_J_K=5,ambient_K_W=2),dt_s=1.)
    spec["modes"][0]["duration_s"]=10.
    spec["modes"].append(dict(name="Off",duration_s=10.))
    r=solve(spec,tmp_path)
    exact=20+20*(1-math.exp(-1))
    decay=1.1**-10
    assert r["peak_C"]==pytest.approx(20+20*(1-decay))
    assert r["modes"]["Off"]["final_C"]["Die"]==pytest.approx(20+20*(1-decay)*decay)
    fine=solve(dict(spec,dt_s=.1))
    assert abs(fine["peak_C"]-exact)<.11*abs(r["peak_C"]-exact)
    with (tmp_path/"thermal.csv").open() as f:
        rows=list(csv.DictReader(f))
    assert len(rows)==20 and float(rows[-1]["time_s"])==20
    assert float(rows[-1]["stored_W"])<0
    assert r["max_balance_error_W"]<1e-10


def test_radiation_solar():
    spec=single(area_m2=.02,emissivity=.8,solar_area_m2=.01,absorptance=.5)
    spec["modes"][0].update(irradiance_W_m2=800)
    expected=(14/(.02*.8*5.670374419e-8)+293.15**4)**.25-273.15
    assert solve(spec)["peak_C"]==pytest.approx(expected)


def test_cold_plate_and_outlet(tmp_path):
    spec=single()
    spec["cold_plates"]=[dict(node="Die",ua_W_K=2,flow_kg_s=.001,cp_J_kgK=4000,inlet_C=24)]
    spec["modes"].append(dict(name="Low",flow_scale=.5,inlet_C=26,power_W={"Die":10}))
    r=solve(spec,tmp_path)
    assert r["modes"]["Test"]["peak_C"]==pytest.approx(24+10/(4*(1-math.exp(-.5))))
    assert r["peak_C"]==pytest.approx(26+10/(2*(1-math.exp(-1))))
    with (tmp_path/"thermal.csv").open() as f:
        rows=list(csv.DictReader(f))
    assert float(rows[1]["outlet_C_1"])==pytest.approx(31)


def test_peltier(tmp_path):
    spec=single()
    spec["nodes"]["Sink"]=dict(ambient_K_W=.5)
    spec["coolers"]=[dict(cold="Die",hot="Sink",seebeck_V_K=.03,current_A=2,
                          resistance_ohm=1,conductance_W_K=.8)]
    r=solve(spec,tmp_path)
    a,b=[r["node_peaks_C"][node] for node in ("Die","Sink")]
    cold=.06*(a+273.15)-2-.8*(b-a)
    hot=.06*(b+273.15)+2-.8*(b-a)
    assert cold==pytest.approx(10)
    assert hot==pytest.approx((b-20)/.5)
    assert a<b and r["max_balance_error_W"]<1e-10


def test_throttling_and_corners(tmp_path):
    spec=single(switched_F=1e-8,ambient_K_W=2,limit_C=49,
                throttle=dict(sensor="Die",setpoint_C=40,gain_per_K=.025))
    spec["modes"]=[dict(name="low",voltage_V=.5,frequency_Hz=1e9),
                   dict(name="high",voltage_V=1,frequency_Hz=2e9)]
    r=solve(spec,tmp_path)
    assert r["modes"]["low"]["peak_C"]==pytest.approx(25)
    assert r["peak_C"]==pytest.approx(50)
    assert r["modes"]["high"]["final_applied_W"]==pytest.approx(15)
    assert not r["modes"]["high"]["limits_met"]
    with (tmp_path/"thermal.csv").open() as f:
        row=list(csv.DictReader(f))[1]
    assert float(row["sensor_C_Die"])==pytest.approx(50)
    assert float(row["error_K_Die"])==pytest.approx(10)
    assert float(row["fraction_Die"])==pytest.approx(.75)


def test_multimode_package(tmp_path):
    spec=json.loads(Path("examples/heatnet.json").read_text())
    r=solve(spec,tmp_path)
    assert r["exceeded_limits"]==0
    assert r["peak_C"]==pytest.approx(81.825575)
    assert r["peak_node"]=="Die"
    assert r["max_balance_error_W"]<1e-6
    assert "Node temperatures" in (tmp_path/"report.html").read_text(encoding="utf8")
    del spec["nodes"]["Die"]["throttle"]
    assert solve(spec)["exceeded_limits"]>=1


@pytest.mark.parametrize("data",[
    single(),single(area_m2=.2,emissivity=1.1),single(ambient_K_W=0),
    single(ambient_K_W=np.nan),single(ambient_K_W=1,switched_F=1e-8),
    dict(single(ambient_K_W=1),dt_s=.2),
    dict(single(ambient_K_W=1),modes=[dict(name="invalid",power_W={"Missing":1})]),
    dict(single(ambient_K_W=1),links=[dict(a="Die",b="Die",resistance_K_W=1)])])
def test_reject_invalid(data):
    with pytest.raises(ValueError):
        solve(data)
