"""Analytic differential two-ports. No downloaded data required."""
import numpy as np
import pytest
from skrf.network import s2t, t2s

from benchmarks.field_holdout import errors, propagate


def test_unequal_launches_and_changed_propagation():
    f = np.linspace(1e8, 10e9, 101)
    g = .4 + 2j * np.pi * f * 5e-9
    model = g * 1.1
    left = s2t(np.array([[[.1, .75], [.75, -.1]]]))
    right = s2t(np.array([[[-.2, .65], [.65, .2]]]))

    def channel(length):
        t = np.zeros((len(f), 2, 2), dtype=complex)
        t[:, 0, 0], t[:, 1, 1] = np.exp(-length), np.exp(length)
        return t2s(left @ t @ right)

    a, b = channel(.05 * g), channel(.75 * g)
    predicted, _ = propagate(a, b, g * .70, model, .35)
    np.testing.assert_allclose(predicted, channel(.05 * g + .35 * model), atol=1e-12)
    with pytest.raises(ValueError, match="Ambiguous"):
        propagate(a, a, g * .70, model, .35)
    with pytest.raises(ValueError, match="passive"):
        propagate(a, b, g * .70, -model, .35)


def test_delay_sign_and_magnitude():
    f = np.linspace(1e8, 10e9, 101)
    a = np.zeros((len(f), 2, 2), dtype=complex)
    a[:, 1, 0] = a[:, 0, 1] = .7
    measured = .9 * a * np.exp(-2j * np.pi * f[:, None, None] * 200e-12)
    r = errors(f, measured, a)
    assert r["measured_minus_predicted_delay_ps"] == pytest.approx(200)
    assert r["insertion_MAE_dB"] == pytest.approx(-20 * np.log10(.9))


def test_signed_loss_and_peak_frequency():
    f=np.arange(1.,5.)
    measured=np.zeros((4,2,2),complex)
    measured[:,1,0]=.5
    predicted=measured.copy()
    predicted[1,1,0]=.25
    result=errors(f,measured,predicted)
    assert result["within_half_dB_percent"]==75
    assert result["insertion_peak_hz"]==2
    assert result["insertion_bias_dB"]==pytest.approx(20*np.log10(2)/4)
    assert errors(f,predicted,measured)["insertion_bias_dB"]<0
