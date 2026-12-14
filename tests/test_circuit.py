import csv
import json
from pathlib import Path

import numpy as np
import pytest
from emlab.circuit import solve


def sweep(folder):
    with (folder/"sweep.csv").open() as stream:
        return [{k:float(v) for k,v in row.items()} for row in csv.DictReader(stream)]


def test_example_round_trip(tmp_path):
    spec=json.loads(Path("examples/circuit.json").read_text())
    result=solve(spec,tmp_path)
    assert result["dc_output_V"]==pytest.approx(1.096)
    assert result["branch_A"]==pytest.approx({"v1":-.2,"l1":.2})
    assert result["time_samples"]==2001
    assert 1.03<result["min_output_V"]<1.04
    assert 1.11<result["peak_output_V"]<1.12
    assert (tmp_path/"report.html").is_file()
    spec.pop("devices")
    spec["file"]=str(tmp_path/"circuit.cir")
    again=solve(spec)
    for k in ("dc_output_V","noise_rms_V","peak_ac_V","peak_output_V","min_output_V"):
        assert result[k]==pytest.approx(again[k])


def test_ac_rc_and_integrated_noise(tmp_path):
    spec=dict(devices=["V1 i 0 AC 2 90","R1 i o 1k","C1 o 0 1n"],
              probe=["o","0"],ac=dict(start_hz=1,stop_hz=1e11,points=2001))
    r=solve(spec,tmp_path)
    kt=1.380649e-23*300.15
    assert r["noise_rms_V"]==pytest.approx(np.sqrt(kt/1e-9),rel=.0001)
    for row in sweep(tmp_path)[::100]:
        h=1/(1+2j*np.pi*row["frequency_Hz"]*1e-6)
        assert complex(row["real_V"],row["imag_V"])==pytest.approx(2j*h)
        assert row["noise_V_sqrtHz"]==pytest.approx(np.sqrt(4*kt*1000)*abs(h),abs=1e-19)


def test_nonlinear_bias_ac_shot_noise(tmp_path):
    spec=dict(devices=["I1 0 o DC 1m AC 1u","D1 o 0 dideal"],probe=["o","0"],
              ac=dict(start_hz=10,stop_hz=1000,points=3))
    r=solve(spec,tmp_path)
    q=1.602176634e-19
    vt=1.380649e-23*300.15/q
    rd=vt/(1e-3+1e-14)
    assert r["dc_output_V"]==pytest.approx(vt*np.log1p(1e-3/1e-14))
    assert r["peak_ac_V"]==pytest.approx(rd*1e-6)
    assert r["noise_rms_V"]==pytest.approx(rd*np.sqrt(990*2*q*(1e-3+2e-14)),abs=1e-17)
    assert ".model dideal" in (tmp_path/"circuit.cir").read_text()


def test_step_convergence():
    spec=dict(devices=["V1 in 0 PWL(0 0 1n 1)","R1 in out 1k","C1 out 0 1u"],
              probe=["out","0"])
    exact=1-np.exp(-1)
    def error(steps):
        r=solve(dict(spec,transient=dict(stop_s=.001,points=steps+1)))
        assert r["time_samples"]==steps+2
        return abs(exact-r["final_output_V"])
    assert error(1000)<.0002<error(100)


def test_reverse_diode():
    data=dict(devices=["V1 in 0 -12","R1 in o 1meg","D1 o 0 dideal"],probe=["o","0"])
    result=solve(data)
    assert result["dc_output_V"]==pytest.approx(-12+1e-8,abs=1e-10)


@pytest.mark.parametrize("devices",[
    ["R1 x y 1k"],["V1 x 0 1","V2 x 0 2"],["C1 x 0 1u"],
    ["R1 x 0 3","r1 x 0 2"],["R1 x 0 -1"],["Q1 x 0 unspecified"],
    ["V1 x 0 PWL(0 1 0 2)"],["I1 x 0 AC"],["R1 x 0 1KOhm"],
    ["V1 x 0 0","D1 x 0 unsupported"]])
def test_invalid(devices):
    with pytest.raises(ValueError):
        solve(dict(devices=devices,probe=["x","0"]))
