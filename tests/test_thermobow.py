import json
from pathlib import Path
import numpy as np
import pytest
from emlab import thermobow


def case():
    return json.loads(Path("examples/thermobow.json").read_text())


def test_free_expansion_and_bilayer():
    s=case()
    s["airflow"].update(cells=[5,2],pitch_mm=[20,10],thickness_mm=1,heaters=[])
    s.update(stress_free_C=20,layers=[dict(name="A",E_GPa=30,cte_ppm_K=10)])
    grid=np.full((2,5),120.)
    free=thermobow._mechanics(s,grid)
    assert free["peak_abs_MPa"]<1e-9
    assert free["peak_bow_um"]<1e-8
    assert free["base_extension_um"]==pytest.approx(100.)
    s["layers"].append(dict(name="B",E_GPa=30,cte_ppm_K=20,k_W_mK=1.,mm=1))
    r=thermobow._mechanics(s,grid)
    np.testing.assert_allclose(r["curvature_per_m"],.75)
    assert r["peak_bow_um"]==pytest.approx(.75*.1**2/8*1e6)
    assert r["peak_abs_MPa"]==pytest.approx(15)
    assert r["bow_um"][0]==r["bow_um"][-1]==0.


def test_cooling_and_die_load(tmp_path):
    s=case()
    r=thermobow.solve(s,tmp_path)
    assert (tmp_path/"report.html").is_file()
    json.dumps(r,allow_nan=False)
    assert r["force_error_N"]<1e-9 and r["moment_error_N_mm"]<1e-9
    expected=1.2*(.0001/1.2+.0004/130)/.015**2
    assert r["layers"]["Die"]["heater_C"]["Amplifier"]-r["cooling"]["source_C"]["Amplifier"]==pytest.approx(expected)
    assert r["peak_bow_um"]>0 and r["peak_abs_MPa"]>0
    s["airflow"]["pressure_Pa"]*=2
    cool=thermobow.solve(s)
    assert cool["peak_bow_um"]<r["peak_bow_um"]


def test_reject_missing_or_misplaced_source():
    s=case()
    s["layers"][2]["bounds"]=[0,0,2,2]
    with pytest.raises(ValueError,match="outside"):
        thermobow.solve(s)
    s["layers"][2]["heaters"]=[]
    with pytest.raises(ValueError,match="every heater"):
        thermobow.solve(s)
