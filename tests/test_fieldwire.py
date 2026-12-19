import json
from pathlib import Path

import numpy as np
import pytest

from emlab import fieldwire, cable


def example():
    return json.loads(Path("examples/fieldwire.json").read_text())


def test_matched_line_at_zenith(tmp_path):
    spec = example()
    wire = spec["wires"][0]
    h = wire["height_mm"]*1e-3
    length = spec["length_m"]
    eta = cable.MU0*cable.C0
    z = eta/(2*np.pi)*np.arccosh(wire["height_mm"]/wire["radius_mm"])
    wire.update(source_ohm=z, load_ohm=z)
    spec.update(wires=[wire], azimuth_deg=-90, elevation_deg=90, polarization_deg=0)
    result = fieldwire.solve(spec, tmp_path)
    assert (tmp_path/"report.html").is_file()
    data = np.loadtxt(tmp_path/"sweep.csv", delimiter=",", skiprows=1)
    k = data[:, 0]*2*np.pi/cable.C0
    # Uniform excitation with matched ends. Each source launches half the
    # incident plus reflected tangential field into each traveling wave.
    integral = (1-np.exp(-1j*k*length))/(1j*k)
    expected = -1j*np.sin(k*h)*integral*spec["incident_V_m"]
    for column, sign in [(1, 1), (3, -1)]:
        np.testing.assert_allclose(data[:, column]+1j*data[:, column+1], sign*expected,
                                   atol=1e-9, rtol=1e-6)
    r = spec["distance_m"]
    ex = eta*k*np.sin(k*h)*integral*spec["drive_V"]*np.exp(-1j*k*r)/(4*np.pi*r*z)
    np.testing.assert_allclose(data[:, 5]+1j*data[:, 6], ex, rtol=1e-6)
    assert result["margin_V"] == pytest.approx(spec["pickup_limit_V"]-abs(expected).max())


def test_ground_horizontal_null_and_vertical_response():
    spec = dict(example(), elevation_deg=0, polarization_deg=0)
    r = fieldwire.solve(spec)
    assert r["peak_pickup_V"] == pytest.approx(0., abs=1e-12)
    assert r["peak_emission_V_m"] > 0
    assert fieldwire.solve(dict(spec, polarization_deg=90))["peak_pickup_V"] > .001


def test_harness_interaction_and_linearity():
    spec = example()
    result = fieldwire.solve(spec)
    changed = fieldwire.solve(dict(spec, distance_m=2*spec["distance_m"], incident_V_m=100))
    assert changed["peak_emission_V_m"] == pytest.approx(result["peak_emission_V_m"]/2)
    assert changed["peak_pickup_V"] == pytest.approx(result["peak_pickup_V"]*5)
    assert changed["margin_V"] < 0
    solo = fieldwire.solve(dict(spec, wires=spec["wires"][:1]))
    assert result["peak_by_terminal_V"]["Near Feed"] != pytest.approx(solo["peak_by_terminal_V"]["Near Feed"])


def test_invalid_and_far_zone_warning():
    for entry in [dict(elevation_deg=-1), dict(frequency_hz=[1, 0]), dict(er=2), dict(incident_V_m=-1)]:
        with pytest.raises(ValueError):
            fieldwire.solve(dict(example(), **entry))
    assert "extrapolation" in fieldwire.solve(dict(example(), distance_m=.1))["warnings"][-1]
