import json
from pathlib import Path
import pytest
import numpy as np
from emlab.pair3d import solve
from emlab.network import analyze


def test_four_port_balance():
    spec = json.loads(Path("examples/pair3d.json").read_text())
    spec.update(tan_delta=0,resolution=1,longitudinal_cells=10)
    r = solve(spec)
    s = np.array(r["s_real"])+1j*np.array(r["s_imag"])
    summary,_,m = analyze(r["frequency_hz"],s,50,6400)
    assert summary["reciprocity_error"]<1e-8
    assert r["max_relative_residual"]<1e-8
    assert np.max(np.abs(s.conj().transpose(0,2,1)@s-np.eye(4)))<1e-7
    assert 20<summary["nyquist"]["group_delay_ps"]<40
    assert np.abs(m[:,1,0]).min()>.95
    with pytest.raises(ValueError,match="skin depths"):
        solve(dict(spec,thickness_mm=.001))


def test_metal_and_ply_effects():
    spec=json.loads(Path("examples/layered3d.json").read_text())
    spec.update(resolution=1,longitudinal_cells=8)
    def run(settings):
        r=solve(settings)
        s=np.array(r["s_real"])+1j*np.array(r["s_imag"])
        assert sum(r["mesh"]["dielectric_tetrahedra"].values())==r["mesh"]["tetrahedra"]
        assert r["max_relative_residual"]<1e-7
        assert np.max(abs(s-s.transpose(0,2,1)))<1e-8
        assert np.max(np.linalg.svd(s,compute_uv=False))<1.00001
        return r,analyze(r["frequency_hz"],s,50,6400)[0]["nyquist"]
    rough,rr=run(spec)
    smooth,sr=run(dict(spec,trace_roughness={"model":"smooth"},plane_roughness={"model":"smooth"}))
    assert rr["insertion_loss_dB"]>sr["insertion_loss_dB"]
    assert rough["trace_rs_ohm"][-1]>smooth["trace_rs_ohm"][-1]
    assert set(rough["mesh"]["dielectric_tetrahedra"])=={"below_1","below_2","gap","above_1"}
    _,light=run(dict(spec,above_layers=[dict(spec["above_layers"][0],er=2)]))
    assert light["group_delay_ps"]<rr["group_delay_ps"]


def test_identical_split_has_no_effect():
    spec=json.loads(Path("examples/pair3d.json").read_text())
    spec.update(frequency_hz=[2e9,3e9],longitudinal_cells=3)
    whole=solve(spec)
    split=solve(dict(spec,below_layers=[{"thickness_mm":spec["height_mm"]/2}]*2))
    for key in ("s_real","s_imag"):
        np.testing.assert_allclose(whole[key],split[key],atol=1e-9)
