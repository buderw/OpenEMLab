import json
from pathlib import Path

import numpy as np
import pytest

from emlab import rom, diegrid


def example():
    return json.loads(Path("examples/rom.json").read_text())


def test_ladder():
    r = rom.solve(example())
    assert r["states"]==4 and r["original_states"]==6
    np.testing.assert_allclose(r["dc_ohm"],[[1,1],[1,2.9]])
    assert r["max_error_V"]<.01
    assert rom.solve(dict(example(),moments=3))["max_error_V"]<1e-12


def test_rc_step():
    spec = dict(devices=["R1 a 0 2","C1 a 0 1"],ports=[["a","0"]],moments=1,
                time_s=np.linspace(0,1,1001),current_A=[[0]]+[[1]]*1000,shunt_S=[.5])
    assert rom.solve(spec)["final_V"][0]==pytest.approx(1-np.exp(-1),rel=.0004)


@pytest.mark.parametrize("ext",["mat","json"])
def test_resume(tmp_path,ext):
    spec = example()
    r = rom.solve(spec,tmp_path)
    s = dict(file=str(tmp_path/("rom."+ext)),
             **{k:spec[k] for k in ("time_s","current_A","shunt_S")})
    np.testing.assert_allclose(rom.solve(s)["final_V"],r["final_V"])
    s.update(resume=True,time_s=[0,1e-9],current_A=[[0,0],[0,0]])
    continuation = rom.solve(s)
    spec["time_s"].append(81e-9)
    spec["current_A"].append([0,0])
    np.testing.assert_allclose(continuation["final_V"],rom.solve(spec)["final_V"])


def test_die_import(tmp_path):
    die = json.loads(Path("examples/diegrid.json").read_text())
    die["loads"] = [dict(name="sink",cell=[2,0],current_A=[0,1,1])]
    die["time_ps"] = [0,2,4]
    observed = diegrid.solve(die,tmp_path)["load_V"]["sink"][-1]
    r = rom.solve(dict(file=str(tmp_path/"die.cir"),ports=[["n2","n42"]],moments=1,
                       time_s=[0,2e-12,4e-12],current_A=[[0],[1],[1]]))
    assert abs(r["final_V"][0]-(die["supply_V"]-observed))<=r["max_error_V"]+1e-12


@pytest.mark.parametrize("key,value",[("moments",0),("shunt_S",[1,-1]),("ports",[["a","a"]]),
                                      ("devices",["R1 a f 1"])])
def test_reject(key,value):
    with pytest.raises(ValueError):
        rom.solve(dict(example(),**{key:value}))
