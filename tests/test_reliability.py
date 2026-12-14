import csv
import json
import math
from pathlib import Path
import numpy as np
import pytest
from emlab.reliability import solve, _cycles


def profile():
    return json.loads(Path("examples/reliability.json").read_text())


def test_closed_rainflow_reversal_and_phase():
    for values,expected in [
        ([3,3,3],[]), ([1,3,5,4,2,1],[4]), ([2,7,3,5,1],[2,6]),
        ([0,3,0,3,0,3],[3,3,3]), ([0,5,1,4,2,3],[1,3,5])]:
        for offset in range(len(values)):
            assert sorted(_cycles(np.roll(values,offset)))==expected
            assert sorted(_cycles(np.roll(values[::-1],offset)))==expected


def test_fatigue_curve_and_miner_sum(tmp_path):
    spec=profile()
    spec.pop("beam")
    spec.pop("electromigration")
    spec["joint"].update(height_mm=1,reference_range=.01,exponent=2,reference_cycles=100)
    spec["joint"]["board"]["cte_ppm_K"]=20
    spec["joint"]["package"]["cte_ppm_K"]=10
    for state,x in zip(spec["states"],[25,125,50,100]):
        state["temperature_C"]=dict(Package=x,Board=x)
    r=solve(spec,tmp_path)
    assert r["joint"]["cycles_per_block"]==2
    assert r["joint"]["damage_per_block"]==pytest.approx((1+.25)/100)
    assert r["max_damage"]==pytest.approx(12.5)
    with (tmp_path/"sweep.csv").open() as f:
        rows=list(csv.DictReader(f))
    assert float(rows[1]["shear_x"])==pytest.approx(-.008)
    assert float(rows[1]["shear_y"])==pytest.approx(-.006)
    assert (tmp_path/"report.html").is_file()
    spec["joint"]["package"]["cte_ppm_K"]=20
    assert solve(spec)["joint"]["blocks_to_unit_damage"] is None


def test_black_reference_and_arrhenius():
    spec=profile()
    spec.pop("beam")
    spec.pop("joint")
    spec["states"]=[dict(duration_s=3600,temperature_C={"Trace":100},density_A_mm2=50)]
    assert solve(spec)["electromigration"]["equivalent_hours"]==pytest.approx(20000)
    spec["states"][0]["density_A_mm2"]=100
    assert solve(spec)["electromigration"]["equivalent_hours"]==pytest.approx(5000)
    spec["states"][0]["temperature_C"]["Trace"]=125
    expected=5000*math.exp(.7/8.617333262145e-5*(1/398.15-1/373.15))
    assert solve(spec)["electromigration"]["equivalent_hours"]==pytest.approx(expected)
    spec["states"].append(dict(duration_s=3600,temperature_C={"Trace":25},density_A_mm2=0))
    assert solve(spec)["electromigration"]["equivalent_hours"]==pytest.approx(2*expected)
    spec["states"][0]["density_A_mm2"]=0
    assert solve(spec)["electromigration"]["equivalent_hours"] is None


def test_elastic_bilayer():
    layer=dict(node="a",modulus_MPa=20000,thickness_mm=1,cte_ppm_K=10)
    beam=dict(length_mm=20,width_mm=10,layers=[layer,dict(layer,node="b")])
    state=dict(duration_s=1,temperature_C=dict(a=25,b=125))
    spec=dict(states=[state],reference_C=25,repeats=1,beam=beam)
    r=solve(spec)
    assert r["peak_abs_stress_MPa"]==pytest.approx(10)
    assert r["peak_abs_bow_mm"]==pytest.approx(.00075*20**2/8)
    state["temperature_C"]["a"]=125
    assert solve(spec)["peak_abs_stress_MPa"]==pytest.approx(0,abs=1e-12)
    state.update(force_N=200,moment_N_mm=50)
    assert solve(spec)["peak_abs_stress_MPa"]==pytest.approx(10+50*6/(10*2**2))


def test_transient_transfer():
    thermal=dict(ambient_C=25,dt_s=1,nodes={"Trace":dict(ambient_K_W=2,capacity_J_K=1)},
                 modes=[dict(name="a",duration_s=2,power_W={"Trace":10})])
    spec=dict(heatnet=thermal,repeats=10,mode_loads={"a":dict(density_A_mm2=50)},
              electromigration=profile()["electromigration"])
    states=[dict(duration_s=1,density_A_mm2=50,temperature_C={"Trace":25+20*(1-(2/3)**i)}) for i in (1,2)]
    manual=solve(dict(states=states,repeats=10,electromigration=spec["electromigration"]))
    assert solve(spec)["max_damage"]==pytest.approx(manual["max_damage"])


def test_example_and_invalid():
    spec=profile()
    r=solve(spec)
    assert r["mission_hours"]==4500
    assert r["max_damage"]==pytest.approx(.19077755)
    json.dumps(r,allow_nan=False)
    for attr,v in [("repeats",0),("repeats",True),("states",[]) ,("reference_C",-274)]:
        with pytest.raises(ValueError):
            solve(dict(spec,**{attr:v}))
    for item,key,value in [("joint","height_mm",0),("electromigration","reference_hours",-1),
                           ("beam","length_mm",0),("joint","exponent",np.nan)]:
        with pytest.raises(ValueError):
            solve(dict(spec,**{item:dict(spec[item],**{key:value})}))
