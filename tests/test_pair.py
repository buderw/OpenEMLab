import json
from pathlib import Path

import numpy as np
import pytest
from scipy.special import ellipk

from emlab.pair import solve


def example(name):
    return json.loads((Path(__file__).parents[1]/"examples"/(name+".json")).read_text())


def matrix(result):
    return np.array(result["s_real"]) + 1j*np.array(result["s_imag"])


def test_centered_stripline_elliptic_integral_and_refinement():
    # Zero-thickness coupled stripline conformal map, docs/PAIR.md.
    p = dict(example("pair_stripline"), thickness_mm=0, rho_ohm_m=0, tan_delta=0)
    factor = np.pi / (4*p["height_mm"])
    u = np.tanh(factor*p["width_mm"])
    v = np.tanh(factor*(p["width_mm"] + p["gap_mm"]))
    k = np.array([u/v, u*v])
    z = (299792458e-7*np.pi/np.sqrt(p["er"])) * ellipk(1-k*k) / ellipk(k*k)
    errors = []
    for n in (8,16,32):
        modes = solve(dict(p, cells_per_height=n))["modes"]
        measured = np.array([modes[m]["impedance_ohm"] for m in ("odd","even")])
        errors.append(np.abs(measured/z-1))
    assert (np.diff(errors,axis=0)<0).all()
    assert np.max(errors[1]) < 0.006
    assert np.max(errors[2]) < 0.003


def test_lossless_matched_differential_phase_and_passivity():
    p = dict(example("pair_stripline"), rho_ohm_m=0, tan_delta=0)
    p["z0_ohm"] = solve(p)["impedance_diff_ohm"]/2
    result = solve(p)
    s = matrix(result)
    f = np.array(result["frequency_hz"])
    delay = p["length_mm"] * 1e-3 * np.sqrt(p["er"]) / 299792458
    np.testing.assert_allclose(result["delay_diff_s"], delay)
    np.testing.assert_allclose(s[:,0,0]-s[:,0,1], 0, atol=1e-13)
    np.testing.assert_allclose(s[:,2,0]-s[:,2,1], np.exp(-2j*np.pi*f*delay), atol=1e-12)
    np.testing.assert_allclose(np.linalg.svd(s, compute_uv=False), 1, atol=1e-12)


@pytest.mark.parametrize("name", ["pair", "pair_stripline", "pair_wideband"])
def test_lossy_reciprocity_passivity_and_dc_series_resistor(name):
    p = example(name)
    result = solve(p)
    json.dumps(result, allow_nan=False)
    s = matrix(result)
    np.testing.assert_allclose(s, s.transpose(0,2,1))
    assert np.linalg.svd(s, compute_uv=False).max() < 1+1e-12
    resistance = p["rho_ohm_m"] * p["length_mm"]*1000/(p["width_mm"]*p["thickness_mm"])
    reflection = resistance/(2*p["z0_ohm"]+resistance)
    np.testing.assert_allclose(s[0,:,0], [reflection,0,1-reflection,0], atol=1e-13)
    assert abs(s[-1,2,0]-s[-1,2,1]) < abs(s[0,2,0])
    assert result["impedance_diff_ohm"] < 4*result["impedance_common_ohm"]


def test_dielectric_reference_and_dispersion():
    fixed, wide = solve(example("pair")), solve(example("pair_wideband"))
    i = wide["frequency_hz"].index(1e9)
    np.testing.assert_allclose(matrix(fixed)[i], matrix(wide)[i], atol=1e-13)
    for mode in wide["modes"].values():
        assert (np.diff(mode["c_at_frequency_f_per_m"])<0).all()
        assert min(mode["g_s_per_m"]) >= 0
        assert 1 < mode["effective_er"] < 4.1
        assert 0 < mode["dielectric_participation"] < 1


def test_half_fields_and_alias_warning():
    p = dict(example("pair"), include_fields=True, points=3)
    r = solve(p)
    assert any("alias" in w for w in r["warnings"])
    for mode, result in r["modes"].items():
        phi = np.array(result["potential_v"])
        assert phi.shape == (len(r["mesh"]["y_mm"]), len(r["mesh"]["x_mm"]))
        assert (phi[0,:] == 0).all()
        assert (phi[:,0] == 0).all() == (mode=="odd")
        assert phi.max() == 1


@pytest.mark.parametrize("change", [
    dict(width_mm=0), dict(gap_mm=-1), dict(er=0.9), dict(thickness_mm=0),
    dict(tan_delta=-0.1), dict(height_mm=np.nan), dict(points=1),
    dict(kind="broadside"), dict(top_height_mm=0.1), dict(cells_per_height=True),
    dict(frequency_hz=[0]), dict(z0_ohm=0), dict(dielectric_model="unknown"),
    dict(dielectric_model="wideband", relaxation_high_hz=1e6),
])
def test_bad_specs(change):
    with pytest.raises(ValueError):
        solve(dict(example("pair"), **change))
