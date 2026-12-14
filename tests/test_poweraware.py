"""Charge, network and eye checks with analytic and independently swept references."""
import csv
import json
from pathlib import Path

import numpy as np
import pytest

from emlab import pdn,poweraware


def example():
    return json.loads(Path("examples/poweraware.json").read_text())


def ideal():
    spec=example()
    spec.update(rate_mtps=1000,rise_ps=100,samples_per_ui=64,training_ps=0,
                data={"DQ0":{"pattern":"0011","delay_ps":0}},strobe={"delay_ps":0},
                pulse_sigma_ps=50,rise_pC=0,fall_pC=0)
    # DC series feed, return and separate unaffected RX reference.
    spec["pdn"]["branches"]=[
        {"name":"feed","from":"vdd","to":"ref","r_ohm":.2},
        {"name":"return","from":"gnd","to":"ref","r_ohm":.05},
        {"name":"rx","from":"remote","to":"ref","r_ohm":.1}]
    return spec


def test_dc_drop_and_eye(tmp_path):
    study=ideal()
    study["current_profiles"]=[dict(port="TX",pwl_ps_A=[[0,.5],[4000,.5]])]
    result=poweraware.solve(study,tmp_path)
    assert result["peak_tx_droop_mV"]==pytest.approx(125)
    assert result["peak_ground_shift_mV"]==pytest.approx(25)
    signal=result["signals"]["DQ0"]
    assert signal["quiet"]["height_at_sample_mV"]==pytest.approx(1100)
    assert signal["switching"]["height_at_sample_mV"]==pytest.approx(975)
    assert signal["switching"]["margin_mV"]==pytest.approx(450-study["threshold_mV"])
    assert (tmp_path/"report.html").is_file()
    with (tmp_path/"transient.csv").open() as stream:
        rows=list(csv.DictReader(stream))
    assert len(rows)==256
    np.testing.assert_allclose([float(r["delta_1_V"]) for r in rows],-.125)
    assert (tmp_path/"sweep.csv").is_file()


def test_charge_and_pattern():
    study=ideal()
    study.update(rise_pC=2,fall_pC=1)
    t=np.arange(256)*1000/64
    current=poweraware._loads(study,{"DQ0":np.array([0,0,1,1])},t,1000,64,["TX"])
    assert current.sum()*1000/64==pytest.approx(3)
    assert current[128,0]/current[0,0]==pytest.approx(2)
    a=poweraware._bits({"seed":"10001"},5)
    assert not np.array_equal(a,poweraware._bits({"seed":"11111"},5))
    assert np.array_equal(a,poweraware._bits({"seed":"10001"},5))
    assert poweraware._bits({"pattern":"0011"},5).tolist()==[0,0,1,1]


def test_harmonics_match_pdn():
    net=example()["pdn"]
    count=512
    t=np.arange(count)*2*np.pi/count
    loads=np.column_stack([.1+.05*np.cos(t),.2+.01*np.sin(t),np.zeros(count)])
    delta,hz,response,current,residual=poweraware._solve_rails(net,loads,2.5)
    _,z,_=pdn.sweep(dict(net,start_hz=hz[1],stop_hz=hz[2],points=2))
    np.testing.assert_allclose(response[1],-z[0]@current[1],atol=1e-12)
    np.testing.assert_allclose(delta.mean(axis=0),[-.004,-.0095,.001],atol=1e-12)
    assert residual<1e-12


def test_idle_and_noise_failure():
    study=ideal()
    idle=poweraware.solve(study)
    signal=idle["signals"]["DQ0"]
    assert signal["quiet"]==signal["switching"]
    study["threshold_mV"]=500
    study["current_profiles"]=[dict(port="TX",pwl_ps_A=[[0,.5],[4000,.5]])]
    result=poweraware.solve(study)
    assert (result["quiet_failures"],result["switching_failures"])==(0,1)


def test_invalid_settings():
    with pytest.raises(ValueError,match="Return"):
        poweraware.solve(dict(ideal(),return_port="TX"))
    with pytest.raises(ValueError,match="pulse sigma"):
        poweraware.solve(dict(ideal(),pulse_sigma_ps=1))
    with pytest.raises(ValueError,match="PWL"):
        poweraware.solve(dict(ideal(),current_profiles=[dict(port="TX",pwl_ps_A=[[0,0],[100,1]])]))
    with pytest.raises(ValueError,match="seed"):
        poweraware._bits({"seed":"00000"},5)
    spec=ideal()
    spec["pdn"]["branches"][0]["c_f"]=1e-6
    with pytest.raises(ValueError,match="Singular"):
        poweraware.solve(spec)
