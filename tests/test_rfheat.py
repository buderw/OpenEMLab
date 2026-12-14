import json
from pathlib import Path
import numpy as np
import pytest
from emlab import pair,pair3d,cutout,rfheat,network


def example(name):
    return json.loads(Path(f"examples/{name}.json").read_text())


def test_integrated_heat_matches_waves(tmp_path):
    spec=example("rfheat")
    r=rfheat.solve(spec,tmp_path)
    f,s,_=network.read(tmp_path/"channel.s4p")
    missing=1-np.linalg.norm(s@network.T[0],axis=1)**2
    assert missing@spec["incident_W"]==pytest.approx(r["absorbed_W"],abs=1e-9)
    assert r["max_energy_error"]<1e-9 and r["history"][-1]["residual_K"]<.001
    assert r["copper_C"]>spec["thermal"]["ambient_C"]
    assert r["history"][-1]["copper_W"]>r["history"][0]["copper_W"]
    assert all(v>=0 for v in r["absorbed_by_region_W"].values())
    with pytest.raises(ValueError):
        rfheat.solve(dict(spec,incident_W=[-1]))


def test_uniform_faces():
    spec=example("materials")
    same={"trace_top":spec["trace_roughness"],"plane_lower":spec["plane_roughness"]}
    r=pair.solve(spec)
    q=pair.solve(dict(spec,face_roughness=same))
    np.testing.assert_allclose(q["s_real"],r["s_real"],atol=1e-12)
    m=r["modes"]["odd"]
    assert sum(m["face_factor_per_m"].values())==pytest.approx(m["signal_surface_factor_per_m"]+m["ground_surface_factor_per_m"])
    changed=pair.solve(dict(spec,face_roughness={"trace_top":{"model":"smooth"}}))
    assert changed["modes"]["odd"]["r_ohm_per_m"][-1]<m["r_ohm_per_m"][-1]


def test_cutout_faces():
    spec=dict(example("cutout"),mesh_mm=.4,conductor="perturbation",frequency_hz=[2e9,3e9])
    r=cutout.solve(spec)
    q=cutout.solve(dict(spec,face_roughness={"trace_bottom":{"model":"smooth"}}))
    np.testing.assert_allclose(q["s_real"],r["s_real"],atol=1e-12)
    a=q["loss_fractions"][0]
    assert a["trace_top"]+a["trace_bottom"]==pytest.approx(r["loss_fractions"][0]["trace"])
    assert a["plane_top"]>a["plane_bottom"]
    with pytest.raises(ValueError,match="face"):
        pair3d.solve(dict(example("layered3d"),face_roughness={"barrel":{}}))
