from pathlib import Path
import json
import numpy as np
import pytest
from emlab.scatter import solve,_wire,ETA


def example():
    return json.loads(Path("examples/scatter.json").read_text())


def test_broadside_and_null():
    s=example()
    del s["wire"]
    s["azimuth_deg"]=[0,np.rad2deg(np.arcsin(.25)),180]
    r=solve(s)
    peak=4*np.pi*.2**2/.1**2
    np.testing.assert_allclose(r["rcs_m2"],[peak,0,peak],atol=1e-20)


def test_coherent_cancellation():
    s=example()
    del s["wire"]
    s["plates"].append(dict(s["plates"][0],center_m=[.025,.75,0]))
    r=solve(s)
    assert r["rcs_m2"][10]<1e-22


def test_radiated_power():
    x,w=np.polynomial.legendre.leggauss(64)
    dirs=np.column_stack((np.sqrt(1-x*x),np.zeros_like(x),x))
    k=20*np.pi
    moment,wire=_wire(example()["wire"],k,dirs)
    radiated=2*np.pi*(w@((1-x*x)*abs(moment[:,2])**2))*(k*ETA/(4*np.pi))**2/(2*ETA)
    assert wire["extracted_W"]==pytest.approx(radiated,rel=1e-8)
    assert wire["radiated_W"]==pytest.approx(radiated,rel=1e-8)
    assert wire["modal_relative_error"]<.005
    assert .9<wire["modes"][0]["significance"]<=1


def test_refine(tmp_path):
    spec=example()
    solve(spec,tmp_path)
    assert (tmp_path/"sweep.csv").is_file()
    del spec["plates"]
    r=solve(spec)
    spec["wire"]["segments"]=24
    assert solve(spec)["peak_rcs_m2"]==pytest.approx(r["peak_rcs_m2"],rel=.02)


def test_bad_mesh():
    s=example()
    s["wire"]["segments"]=3
    with pytest.raises(ValueError):
        solve(s)
