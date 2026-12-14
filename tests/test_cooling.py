import csv
import json
from pathlib import Path
import math
import pytest
from emlab import cooling


def example():
    return json.loads(Path("examples/cooling.json").read_text())


def simple():
    # At 1 L/min with two identical parallel ducts, each dissipates 50 Pa.
    area=1e-4
    rho=1000.
    speed=(1./60000.)/(2*area)
    k=50/(rho*.5*speed**2)
    unit=dict(name="Plate",diameter_mm=12,area_mm2=area*1e6,k=k,power_W=10.,ua_W_K=3.)
    return dict(inlet_C=25,speeds=[.5,1],primary=dict(rho_kg_m3=rho,
        cp_J_kgK=4200,mu_Pa_s=.001,curve=[[0,100],[2,0]],
        branches={"A":[unit],"B":[unit.copy()]}))


def test_parallel_pressure_and_affinity():
    data=simple()
    data["primary"]["branches"]["A"][0]["limit_C"]=28
    result=cooling.solve(data)
    assert result["exceeded_limits"]==2
    for row in result["cases"]:
        s=row["speed"]
        assert row["primary_flow_L_min"]==pytest.approx(s)
        assert row["primary_head_Pa"]==pytest.approx(50*s*s)
        assert row["hydraulic_W"]==pytest.approx(50*s**3/60000)
        assert row["primary_exit_C"]==pytest.approx(25+20/(70*s))
        wall=25+10/(35*s*(1-math.exp(-3/(35*s))))
        assert row["peak_wall_C"]==pytest.approx(wall)
    assert result["paths"][0]["flow_L_min"]==pytest.approx(.25)


def test_laminar_round_pipe():
    # Poiseuille resistance, derived directly from viscosity, radius and length.
    seg=cooling._segment(dict(name="Tube",diameter_mm=5,length_mm=1000),998,.001)
    q=1e-6
    assert seg(q)==pytest.approx(8*.001*q/(math.pi*.0025**4))
    assert seg(q*2)==pytest.approx(2*seg(q))
    assert cooling._friction(1e5,0)==pytest.approx(.01782,rel=.001)
    assert cooling._friction(1e5,.005)>cooling._friction(1e5,0)


def test_screen_reynolds_and_jet_velocity():
    seg=cooling._segment(dict(name="Mesh",diameter_mm=10,area_mm2=100,
        screen=dict(hole_mm=1,open_fraction=.5,re_k=[[10,5],[1000,.5]])),1000,.001)
    # Jet velocity 0.1 m/s, hole Re=100 gives log-interpolated K.
    row=seg(5e-6,True)
    assert row["screen_Re"]==pytest.approx(100)
    assert row["drop_Pa"]==pytest.approx(5*math.sqrt(5*.5))
    assert not row["clamped"]
    assert seg(5e-8,True)["clamped"]


def test_exchanger_balance(tmp_path):
    assert cooling._exchange(100,50,50)==pytest.approx(2/3)
    r=cooling.solve(example(),tmp_path)
    assert r["primary_flow_L_min"]==pytest.approx(2.119005,rel=1e-6)
    assert r["peak_wall_C"]==pytest.approx(58.74946,rel=1e-6)
    assert r["max_balance_error_W"]<1e-8
    for c in r["cases"]:
        assert c["pressure_error_Pa"]<1e-6
        p=c["primary_flow_L_min"]*998*4180/60000
        a=c["secondary_flow_L_min"]*1.18*1006/60000
        assert p*(c["primary_exit_C"]-c["primary_inlet_C"])==pytest.approx(150)
        assert a*(c["secondary_exit_C"]-28)==pytest.approx(150)
        # Counterflow LMTD heat duty.
        d1=c["primary_exit_C"]-c["secondary_exit_C"]
        d2=c["primary_inlet_C"]-28
        assert 16*(d1-d2)/math.log(d1/d2)==pytest.approx(150)
    with (tmp_path/"paths.csv").open() as stream:
        assert len(list(csv.DictReader(stream)))==25
    assert "Hydraulic power" in (tmp_path/"report.html").read_text(encoding="utf8")
    json.dumps(r,allow_nan=False)


@pytest.mark.parametrize("change",[
    {"curve":[[0,50],[1,50],[2,0]]},{"curve":[[1,40],[2,0]]},
    {"curve":[[0,40],[2,1]]},{"branches":{}},{"mu_Pa_s":0},
    {"rho_kg_m3":float("nan")},{"branches":{"common":[]}},
])
def test_invalid_hydraulics(change):
    data=simple()
    data["primary"].update(change)
    with pytest.raises(ValueError):
        cooling.solve(data)


def test_invalid_thermal_and_screen():
    data=example()
    del data["exchanger_ua_W_K"]
    with pytest.raises(ValueError,match="together"):
        cooling.solve(data)
    data=example()
    data["secondary"]["branches"]["Air"][0]["screen"]["re_k"]=[[10,55],[20,1]]
    with pytest.raises(ValueError,match="increasing"):
        cooling.solve(data)
    data=simple()
    del data["primary"]["branches"]["A"][0]["ua_W_K"]
    with pytest.raises(ValueError,match="ua_W_K"):
        cooling.solve(data)
