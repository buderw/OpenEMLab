import json
from pathlib import Path

import numpy as np
import pytest

from emlab import (board, compare, enclosure, memorycheck, pdn, powergrid,
                   scope, tdr, warpage, weave)


def example(name):
    return json.loads(Path(f"examples/{name}.json").read_text())


def test_assembly_reduction(tmp_path):
    s = example("powergrid")
    result = powergrid.solve(s,tmp_path)
    single = example("board_vias")
    single["mesh_mm"] = s["blocks"][0]["mesh_mm"]
    loop = board.solve(single)["loads"]["U1"]["drop_V"]/5
    expected = np.array([[loop+.002,loop+.002],[loop+.002,2*loop+.004]])
    np.testing.assert_allclose(result["transfer_ohm"],expected,rtol=1e-7)
    assert abs(result["balance_error_W"])<1e-9
    assert result["limited"] and result["demand_fraction"]==.8
    assert result["loads"][1]["voltage_V"]==pytest.approx(1-(expected@[.8,3.2])[1])
    r = result["resistance_ohm"]
    assert r[0][1] is None and r[0][2]+r[1][3]==pytest.approx(loop)
    assert r[2][4]==pytest.approx(.001)
    matrix = np.zeros((8,8))
    for line in (tmp_path/"assembly.cir").read_text().splitlines():
        if line.startswith("R"):
            _,a,b,value = line.split()
            v = np.zeros(8)
            v[int(a[1:])], v[int(b[1:])] = 1,-1
            matrix += np.outer(v,v)/float(value)
    np.testing.assert_allclose(matrix[:2,:4],np.array(result["models"]["A"]["conductance_S"])[:2])
    assert matrix[2,4]==pytest.approx(-1000)
    s["links"].pop()
    with pytest.raises(ValueError,match="Floating"):
        powergrid.solve(s)


def test_enclosure(tmp_path):
    spec = example("enclosure")
    r = enclosure.solve(spec,tmp_path)
    assert abs(r["balance_error_W"])<1e-10
    assert r["peak_C"]==min(x["peak_C"] for x in r["candidates"])
    assert r["selected_cell"]==[11,2]
    spec.pop("move")
    spec.update(cells=[1,1],flow_g_s=[1],cp_J_kgK=1000,heaters=[dict(cell=[0,0],W=2)],
                limit_C=26,pitch_mm=[100,100],h_W_m2K=100)
    r = enclosure.solve(spec)
    assert r["outlet_above_limit_g_s"]==1
    assert r["air_C"][0][0]==pytest.approx(27)
    assert r["peak_C"]==pytest.approx(29)


def test_staged_bonding(tmp_path):
    s = example("warpage")
    r = warpage.solve(s,tmp_path)
    assert r["stages"][1]["peak_MPa"]==pytest.approx(0,abs=1e-9)
    assert r["max_abs_corner_um"]>1
    s["steps"][1]["bond"][0]["cte_ppm_K"]=14
    assert warpage.solve(s)["max_abs_corner_um"]<1e-8
    # Equal stiffness, equal thickness bilayer curvature 3*delta(strain)/(4*t).
    core = s["steps"][0]["bond"][0]
    s["steps"][1]["bond"]=[dict(core,cte_ppm_K=24)]
    assert warpage.solve(s)["stages"][2]["curvature_per_m"]==pytest.approx(-.75)


def test_yarn_integral(tmp_path):
    s = example("weave")
    s.update(length_mm=.96,angles_deg=[0,30])
    r = weave.solve(s,tmp_path)
    expected = .96*(np.sqrt(4.1)-np.sqrt(3.6))/.299792458
    assert r["angles"][0]["worst_ps"]==pytest.approx(expected)
    assert r["worst_at_best_ps"]<1e-12
    assert r["best_deg"]==30


def test_scope(tmp_path):
    spec = example("scope")
    r = scope.solve(spec,tmp_path)
    assert r["failed"]==1
    fast = r["runs"]["fast"]["signal_mV"]
    assert fast["peak_ps"]==110 and fast["max_abs"]==20
    assert fast["rms"]==pytest.approx(20/3)
    spec["runs"][1]["file"]=str(tmp_path/"short.csv")
    (tmp_path/"short.csv").write_text("time_ps,signal_mV\n0,0\n90,0\n")
    with pytest.raises(ValueError,match="cover"):
        scope.solve(spec)


def test_pdn_profiles(tmp_path):
    s = example("regulator")
    assert "Bulk" in pdn.solve(s,tmp_path)["profile_min_ohm"]
    s.update(ports=[dict(name="p",positive="vrm",negative="return")],
             branches=s["branches"][:1],points=2,start_hz=50000)
    f,z,_ = pdn.sweep(s)
    assert z[0,0,0]==pytest.approx(.003+1j*(.002+2*np.pi*f[0]*2e-9))
    s["branches"]=[dict(example("regulator")["branches"][3],**{"from":"vrm","to":"return"})]
    s["start_hz"]=1000
    assert pdn.sweep(s)[1][0,0,0]==pytest.approx(.03-1.59j)
    s["stop_hz"]=1e9
    with pytest.raises(ValueError,match="spanning"):
        pdn.sweep(s)


def test_wave_profile(tmp_path):
    r = compare.solve(example("wavecheck"),tmp_path)
    steps = r["refinement"]["wave_steps"]
    assert len(steps)==2 and all(x["fixed_edges"] for x in steps)
    assert r["refinement"]["stable_both"]==(r["refinement"]["stable_xy"] and r["refinement"]["stable_wave"])
    assert json.loads((tmp_path/"progress.json").read_text())["wave"]==steps
    assert "refresh" not in (tmp_path/"progress.html").read_text()


def test_tdr_echo():
    f = np.linspace(0,40e9,401)
    s = np.zeros((len(f),4,4),complex)
    s[:,0,0] = .1*np.exp(-2j*np.pi*f*350e-12)
    r,_ = tdr.solve(f,s,50,40)
    assert r["near_edges"][0]["round_trip_ps"]==pytest.approx(350,abs=10)
    assert not r["far_edges"]


def test_memory_guard(tmp_path):
    spec = example("memorycheck")
    def strip(x):
        if isinstance(x,dict):
            if "file" in x:
                del x["file"]
                x.setdefault("delay_ps",0)
            for value in x.values():
                strip(value)
    strip(spec)
    r = memorycheck.solve(spec,tmp_path)
    assert r["guard_ps"]>0
    ca = next(x for x in r["signals"] if x["direction"]=="command")
    assert ca["routed"]["margin_ps"]-ca["stressed"]["margin_ps"]==pytest.approx(r["guard_ps"])
    spec["switching"]["rate_mtps"]*=2
    with pytest.raises(ValueError,match="rates"):
        memorycheck.solve(spec)
