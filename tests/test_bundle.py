import json

import numpy as np
import pytest

from emlab import bundle, pair


def setup(**kwargs):
    spec = dict(lanes=2, width_mm=.16, gap_mm=.18, pair_gap_mm=.36, height_mm=.1,
                thickness_mm=.018, length_mm=45, er=3.65, tan_delta=.008,
                cells_per_height=6, frequency_hz=[0, 125e6, 5e9, 26.5625e9, 40e9])
    return {**spec, **kwargs}


def matrix(result):
    return np.array(result["s_real"]) + 1j*np.array(result["s_imag"])


@pytest.mark.parametrize("kind", ["microstrip", "stripline"])
def test_single_lane_reproduces_even_odd_model(kind):
    spec = setup(kind=kind, lanes=1, dielectric_model="wideband",
                 face_roughness={"trace_top": dict(model="huray", radius_um=.5, surface_ratio=2)},
                 plane_roughness=dict(model="hammerstad", rms_um=1))
    actual, modal = bundle.solve(spec), pair.solve(spec)
    np.testing.assert_allclose(matrix(actual), matrix(modal), atol=2e-11)
    np.testing.assert_allclose(actual["impedance_diff_ohm"], [modal["impedance_diff_ohm"]])


def test_osfp_shape_reciprocity_symmetry_and_dc():
    spec = setup(lanes=8, rho_ohm_m=1.724e-8)
    result = bundle.solve(spec)
    json.dumps(result, allow_nan=False)
    z = np.array(result["characteristic_impedance_ohm"])
    assert np.linalg.eigvalsh(z).min()>0
    np.testing.assert_allclose(z,z.T,atol=1e-12)
    np.testing.assert_allclose(z @ result["c_f_per_m"] @ z,result["l_external_h_per_m"],atol=1e-20)
    s = matrix(result)
    assert s.shape == (5, 32, 32)
    assert result["port_order"][14:18] == ["near8+", "near8-", "far1+", "far1-"]
    np.testing.assert_allclose(s, s.transpose(0, 2, 1), atol=1e-12)
    np.testing.assert_allclose(s, s[:, ::-1, ::-1], atol=1e-11)
    assert np.linalg.svd(s, compute_uv=False).max() <= 1+1e-12
    r = spec["rho_ohm_m"] * spec["length_mm"] * 1000/(spec["width_mm"]*spec["thickness_mm"])
    np.testing.assert_allclose(s[0, 16:, :16], np.eye(16)*100/(100+r), atol=1e-13)
    assert all(np.linalg.eigvalsh(result[name]).min() > 0 for name in
               ("c_f_per_m", "l_external_h_per_m", "c_vacuum_f_per_m"))


def test_lossless_homogeneous_half_wave():
    length = 45e-3
    er = 3.65
    half_wave = 299792458/(2*length*np.sqrt(er))
    spec = setup(kind="stripline", rho_ohm_m=0, tan_delta=0, frequency_hz=[half_wave, 40e9])
    s = matrix(bundle.solve(spec))
    np.testing.assert_allclose(s[0, :4, :4], 0, atol=1e-12)
    np.testing.assert_allclose(s[0, 4:, :4], -np.eye(4), atol=1e-12)
    np.testing.assert_allclose(np.linalg.svd(s, compute_uv=False), 1, atol=1e-12)


def test_differential_next_and_fext_fall_with_spacing():
    def coupling(gap):
        s = matrix(bundle.solve(setup(pair_gap_mm=gap)))
        differential = (s[:, :, 0]-s[:, :, 1])/2
        return np.max(abs(differential[:, [2, 6]] - differential[:, [3, 7]]), axis=0)
    close = coupling(.08)
    assert np.all(close > .001)
    assert np.all(coupling(1.2) < close*.1)


@pytest.mark.parametrize("kwargs", [dict(lanes=0), dict(lanes=True), dict(pair_gap_mm=0),
                                     dict(face_roughness={"plane_upper": {"model":"smooth"}})])
def test_input_checks(kwargs):
    with pytest.raises(ValueError):
        bundle.solve(setup(**kwargs))
