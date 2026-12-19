import json
from pathlib import Path
import numpy as np
import pytest
from emlab import magnetics


def example():
    return json.loads(Path("examples/magnetics.json").read_text())


def test_triangle(tmp_path):
    spec=dict(example(),BH_T_A_per_m=[[0,0],[1,500]],gap_mm=0,primary_ohm=0,secondary_ohm=0)
    r=magnetics.solve(spec,tmp_path)
    peak=48/(4*100000*12*48e-6)
    assert r["peak_T"]==pytest.approx(peak)
    assert r["load_W"]==pytest.approx(16**2/3)
    assert r["primary_incremental_H"]==pytest.approx(12**2*48e-6/(500*.065))
    assert r["primary_rms_A"]**2==pytest.approx((16/9)**2+(peak*500*.065/12)**2/3)
    assert "Kcore Lp Ls 1" in (tmp_path/"model.cir").read_text()


def test_bias_and_balance():
    spec=dict(example(),center_T=-.04,drive_us_V=[[5,48],[1,0],[10,-24]])
    r=magnetics.solve(spec)
    assert r["input_W"]==pytest.approx(r["load_W"]+r["copper_W"])
    assert np.min(r["B_T"])==pytest.approx(-.04-48*5e-6/(2*12*48e-6))
    assert r["B_T"].count(-.23)==2
    assert r["time_us"][-1]==pytest.approx(16)
    assert r["secondary_incremental_H"]==pytest.approx(r["primary_incremental_H"]/9)


@pytest.mark.parametrize("key,value",[("drive_us_V",[[1,1],[2,-1]]),("center_T",.2),
                                      ("BH_T_A_per_m",[[0,0],[1,-1]]),("primary_turns",2.5)])
def test_reject(key,value):
    with pytest.raises(ValueError):
        magnetics.solve({**example(),key:value})
