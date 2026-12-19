import json
from pathlib import Path

import numpy as np
import pytest

from emlab import cable


def example():
    return json.loads(Path("examples/cable.json").read_text())


def test_single_wire_exact_and_matched(tmp_path):
    s=example()
    s["wires"]=s["wires"][:1]
    exact=cable.MU0*cable.C0/(2*np.pi*np.sqrt(s["er"]))*np.arccosh(2/.3)
    s["wires"][0].update(source_ohm=exact,load_ohm=exact)
    r=cable.solve(s,tmp_path)
    assert r["Zc_ohm"][0][0]==pytest.approx(exact,rel=1e-6)
    assert r["min_RL_dB"]>120
    data=np.loadtxt(tmp_path/"sweep.csv",delimiter=",",skiprows=1)
    expected=np.exp(-2j*np.pi*data[:,0]*s["length_m"]*np.sqrt(s["er"])/cable.C0)
    np.testing.assert_allclose(data[:,3]+1j*data[:,4],expected,atol=1e-9)


def test_coupling_and_mesh(tmp_path):
    s=example()
    r=cable.solve(s,tmp_path)
    assert (tmp_path/"report.html").exists()
    assert r["victims"]["RX1"]["peak_NEXT_dB"]>r["victims"]["RX2"]["peak_NEXT_dB"]
    assert r["boundary_error_V"]<1e-4
    assert r["boundary_error_V"]<cable.solve(dict(s,panels=12))["boundary_error_V"]
    np.testing.assert_allclose(r["C_pF_m"],cable.solve(dict(s,panels=48))["C_pF_m"],rtol=.001)
    s["wires"][1]["load_ohm"]=25
    changed=cable.solve(s)
    assert changed["reciprocity_error"]<1e-12 and changed["power_error"]<1e-12
    assert changed["victims"]["RX1"]!=r["victims"]["RX1"]


def test_dc_unequal_and_invalid():
    mat=cable._scatter(np.array([0.]),1.,np.array([[80.]]),np.array([50.,100.]))
    assert mat[0,0,0]==pytest.approx(1/3)
    assert mat[0,1,0]==pytest.approx(np.sqrt(8/9))
    for key,value,reason in [("x_mm",0.,"overlap"),("height_mm",.2,"ground"),("near_pin","J1.1","unique")]:
        s=example()
        s["wires"][1][key]=value
        with pytest.raises(ValueError,match=reason):
            cable.solve(s)
