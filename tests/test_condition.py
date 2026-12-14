import json
from pathlib import Path
import numpy as np
import pytest
from emlab import condition,network


def test_sample_projection():
    rng=np.random.default_rng(27)
    a=rng.normal(size=(8,4,4))+1j*rng.normal(size=(8,4,4))
    s=condition.project(a)
    np.testing.assert_allclose(np.linalg.svd(s,compute_uv=False),np.minimum(1,np.linalg.svd(a,compute_uv=False)))
    np.testing.assert_allclose(condition.project(s),s,atol=1e-12)


def test_causal_screen():
    f=np.arange(65)*1e6
    s=np.eye(4)[None,:,:]*np.exp(-2j*np.pi*f[:,None,None]*10/(128e6))
    assert condition.impulse_check(f,s)["max_negative_energy_fraction"]<1e-14
    assert condition.impulse_check(f,s.conj())["max_negative_energy_fraction"]>.999
    with pytest.raises(ValueError):
        condition.impulse_check(f[1:],s[1:])


def test_matrix_and_filter():
    spec=json.loads(Path("examples/condition.json").read_text())
    f,s,z0=network.read(spec["file"],spec["order"])
    result,curves,_=network.analyze(f,s,z0)
    assert len(result["port_return_loss"])==4
    for i in range(4):
        np.testing.assert_allclose(curves[f"port_{i+1}_return_loss_dB"],20)
    r=condition.solve(spec)
    smooth=np.array(r["s_real"])+1j*np.array(r["s_imag"])
    np.testing.assert_allclose(smooth[1],s[:3].mean(axis=0),atol=1e-14)
    with pytest.raises(ValueError):
        condition.solve(dict(spec,smooth_points=2))
