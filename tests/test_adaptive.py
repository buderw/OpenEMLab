"""Regression tests using synthetic networks with a known dense reference."""
import json

import numpy as np
import pytest

from emlab import adaptive


def test_affine_nonuniform_grid_and_held_out_probes():
    f = np.geomspace(1, 100, 101)
    exact = np.array([[[.1j, .005j * x], [.005j * x, .3 - .001 * x]] for x in f])
    calls = []

    def evaluate(i):
        calls.append(i)
        return exact[i]

    s, d = adaptive.sweep(f, evaluate, {"max_samples": 13})
    assert calls[0] == 0 and calls[4] == len(f) - 1
    assert len(calls) == len(set(calls)) == d["direct_samples"] == 13
    assert d["interpolated_samples"] == 88
    assert d["direct_indices"] == sorted(calls)
    assert d["direct_frequency_hz"] == f[sorted(calls)].tolist()
    assert d["max_observed_error"] < 1e-14
    assert json.loads(json.dumps(d, allow_nan=False)) == d
    np.testing.assert_allclose(s, exact, atol=1e-15)
    np.testing.assert_array_equal(s[calls], exact[calls])


def test_resonance_refines_locally_and_retains_direct_samples():
    f = np.linspace(0, 1, 101)
    exact = np.zeros((len(f), 4, 4), complex)
    exact[:, 3, 1] = exact[:, 1, 3] = 1 / (1 + 20j * (f - .52))
    s, d = adaptive.sweep(f, exact.__getitem__, {"tolerance": .01, "max_samples": 80})
    assert d["max_observed_error"] > .01
    assert 0 < d["max_accepted_error"] <= .005
    assert 13 < d["direct_samples"] <= 80
    assert np.max(abs(s - exact)) < .01
    np.testing.assert_array_equal(s, s.transpose(0, 2, 1))
    assert np.linalg.norm(s, ord=2, axis=(1, 2)).max() <= 1 + 1e-12
    for check in d["checks"]:
        a, b = check["interval"]
        for i, err in zip(check["indices"], check["errors"]):
            assert a < i < b
            w = (f[i] - f[a]) / (f[b] - f[a])
            assert err == pytest.approx(abs(exact[i] - ((1 - w) * exact[a] + w * exact[b])).max())


def test_off_center_probe_detects_phase_aliasing_and_cap_stops_solves():
    f = np.linspace(0, 1, 33)
    exact = np.exp(4j * np.pi * f)[:, None, None]
    np.testing.assert_allclose(exact[[0, 16, 32]], 1, atol=1e-14)
    calls = []

    def evaluate(i):
        calls.append(i)
        return exact[i]

    with pytest.raises(ValueError, match="Unresolved.*max_samples"):
        adaptive.sweep(f, evaluate, {"initial_samples": 2, "max_samples": 4})
    assert len(calls) == len(set(calls)) == 4
    s, d = adaptive.sweep(f, exact.__getitem__, {"initial_samples": 2})
    assert d["max_observed_error"] > 1
    assert d["interpolated_samples"] == 0
    np.testing.assert_array_equal(s, exact)


@pytest.mark.parametrize("settings", [
    None, True, {"tol": .1}, {"tolerance": 0}, {"tolerance": float("inf")},
    {"tolerance": True}, {"max_samples": 2.5}, {"max_samples": 1},
    {"initial_samples": 1}, {"initial_samples": 4, "max_samples": 3},
])
def test_invalid_settings_before_solve(settings):
    with pytest.raises(ValueError):
        adaptive.sweep(range(10), lambda i: pytest.fail("unexpected solve"), settings)


@pytest.mark.parametrize("f", [[1], [-1, 0], [1, 1], [2, 1], [1, np.nan], [[1, 2]]])
def test_invalid_grid(f):
    with pytest.raises(ValueError, match="frequencies"):
        adaptive.sweep(f, lambda i: [[0]], {})


@pytest.mark.parametrize("bad", [[0], [[0, 1]], [[np.inf]], np.eye(2), np.empty((0, 0))])
def test_bad_network(bad):
    with pytest.raises(ValueError, match="S matrix"):
        adaptive.sweep([0, 1], lambda i: bad if i else [[1]], {})


@pytest.mark.parametrize("method", ["phase", "cubic"])
def test_parallel_wrapped_phase_and_null(method):
    f = np.linspace(1, 5, 81)
    exact = np.zeros((len(f), 2, 2), complex)
    exact[:, 0, 1] = exact[:, 1, 0] = .8*np.exp(-2j*f)
    exact[:, 0, 0] = .01j*(f-3)
    opts = dict(interpolation=method, tolerance=1e-6)
    calls = []

    def solve(i):
        calls.append(i)
        return exact[i]

    result, audit = adaptive.sweep(f, solve, opts, workers=4)
    serial, ref = adaptive.sweep(f, exact.__getitem__, opts)
    assert sorted(calls) == audit["direct_indices"] == ref["direct_indices"]
    assert len(calls) < len(f)//2
    np.testing.assert_allclose(result, exact, atol=1e-12)
    np.testing.assert_array_equal(result, serial)
    np.testing.assert_array_equal(result, result.transpose(0, 2, 1))


@pytest.mark.parametrize("opts", [dict(workers=w) for w in [0, 9, True]] + [dict(interpolation="bad")])
def test_bad_parallel_options(opts):
    with pytest.raises(ValueError):
        adaptive.sweep([1, 2], lambda i: np.eye(2), opts)


def test_paired_control_drives_refinement_in_parallel():
    from threading import Barrier

    f = np.arange(17)
    control = np.zeros((17, 2, 1, 1), complex)
    control[4, 1, 0, 0] = .25j
    gate = Barrier(2, timeout=10)

    def evaluate(i):
        # Two seeds and then two probes must each run concurrently.
        if i in (0, 8, 2, 4):
            gate.wait()
        return control[i]

    values, audit = adaptive.sweep(f, evaluate, dict(initial_samples=3), workers=2, paired=True)
    assert audit["checks"][0]["refined"]
    np.testing.assert_array_equal(values, control)
