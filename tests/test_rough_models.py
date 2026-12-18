"""Independent impedance checks, including the dispersion integral."""
import csv

import numpy as np
import pytest
from scipy.integrate import quad

from benchmarks import foil_sweep
from benchmarks.te_vias import holdout
from emlab import materials, pair

RHO = 1.724e-8
F = np.array([0., 1e6, 1e9, 1e10, 50e9])


def test_modified_hammerstad_and_causal_resistance():
    spec = dict(model="modified_hammerstad", rms_um=.68, roughness_factor=1.3)
    z = materials.surface_impedance(spec, F, RHO)
    rs = np.sqrt(np.pi*F*RHO*materials._MU)
    expected = 1+.3*2/np.pi*np.arctan(1.4*(.68e-6*rs/RHO)**2)
    np.testing.assert_allclose(z, (1+1j)*rs*expected)
    causal = materials.surface_impedance(dict(spec,model="causal_hammerstad"), F, RHO)
    np.testing.assert_allclose(z.real, causal.real)
    assert causal[0] == 0
    assert np.all(causal.imag[1:] > z.imag[1:])


@pytest.mark.parametrize("x", [1e-5, .01, 1., 100., 1e4])
def test_causal_companion(x):
    # Independent subtraction on t=exp(v). Integral of 1/(t^2-1) is zero in PV.
    def integrand(v):
        return (np.exp(v/2)*np.arctan(x*np.exp(v))-np.arctan(x))/np.sinh(v)
    expected = sum(quad(integrand, a,b, epsabs=1e-11)[0] for a,b in [(-60,0),(0,60)])/np.pi
    assert materials._causal_atan(np.array([x]))[0] == pytest.approx(expected, rel=1e-9)


def test_huray_mixture_only_adds_excess():
    pops = [dict(radius_um=.25,surface_ratio=.6),dict(radius_um=.5,surface_ratio=.4)]
    z = materials.surface_impedance(dict(model="multi_huray",populations=pops),F,RHO)
    smooth = materials.surface_impedance(dict(model="smooth"),F,RHO)
    np.testing.assert_allclose(z, sum(materials.surface_impedance(dict(model="huray",**p),F,RHO)
                                      for p in pops)-smooth)


@pytest.mark.parametrize("spec", [
    dict(model="multi_huray", populations=[]),
    dict(model="multi_huray", populations=[{"model":"smooth"}]),
    dict(model="multi_huray", populations=[dict(radius_um=-1,surface_ratio=1)]),
    dict(model="modified_hammerstad", rms_um=.5,roughness_factor=.8),
    dict(model="causal_hammerstad", rms_um=.5),
])
def test_reject_bad_surfaces(spec):
    with pytest.raises(ValueError):
        materials.surface_impedance(spec,F,RHO)


def test_face_reactivity_and_loss():
    setup = dict(width_mm=.2,gap_mm=.2,height_mm=.15,thickness_mm=.018,
                 er=3.6,length_mm=10,frequency_hz=F.tolist(),cells_per_height=8)
    def solve(face=None):
        rough = dict(model="causal_hammerstad", rms_um=1,roughness_factor=1.7)
        return pair.solve(dict(setup,face_roughness={face:rough} if face else {}))["modes"]["odd"]
    base = solve()
    for face in ("trace_bottom","trace_top","trace_sides","plane_lower"):
        result = solve(face)
        for key in ("alpha_np_per_m","beta_rad_per_m"):
            assert result[key][-1] > base[key][-1]


def test_lane_prediction_excludes_target():
    a = np.arange(24.).reshape(6,4)
    target = holdout(a)[2]
    a[2] += 1000
    np.testing.assert_array_equal(holdout(a)[2], target)


def test_broadband_foil_regression(tmp_path):
    result = foil_sweep.run(tmp_path, cells=8)
    with (tmp_path/"sweep.csv").open() as stream:
        rows = list(csv.DictReader(stream))
    targets = [row for row in rows if row["model_or_face"] == "Digitized"]
    assert len({(row["line"],row["GHz"]) for row in targets}) == 60
    assert all(float(row["dB"]) > 0 for row in rows)
    # These are coarse-mesh regression baselines, not physical tolerances.
    assert result["Smooth MAE dB"] == pytest.approx(2.075, abs=.015)
    assert result["causal_hammerstad All faces MAE dB"] == pytest.approx(1.042, abs=.015)
    assert result["hammerstad All faces MAE dB"] == pytest.approx(.498, abs=.015)
