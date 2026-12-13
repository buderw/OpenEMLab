import json
from pathlib import Path

import numpy as np
import pytest

from emlab import cascade, network, pair


ROOT = Path(__file__).parents[1]


def _s(r):
    return np.array(r["s_real"]) + 1j*np.array(r["s_imag"])


def test_rejoined_line_matches_single_line_with_multiple_reflections():
    # Large, deliberate mismatch at the external ports. Simply multiplying
    # section transmissions and ignoring internal reflections fails here.
    p = json.loads((ROOT/"examples/pair.json").read_text())
    p.update(width_mm=0.35, z0_ohm=64, points=31)
    whole = pair.solve(p)
    r = cascade.solve({
        "frequency_hz":whole["frequency_hz"], "z0_ohm":64,
        "segments":[{"pair":dict(p, length_mm=45)}, {"pair":dict(p, length_mm=55)}]
    })
    np.testing.assert_allclose(_s(r), _s(whole), atol=1e-12)


def test_skew_matches_modal_solution():
    f = np.linspace(0, 20e9, 201)
    r = cascade.solve({
        "frequency_hz":f.tolist(),
        "segments":[{"delay_ps":[8,4]}, {"delay_ps":[2,2]}]
    })
    m = network.T @ _s(r) @ network.T.T
    positive, negative = np.exp(-2j*np.pi*f[None,:]*np.array([[10],[6]])*1e-12)
    np.testing.assert_allclose(m[:,1,0], (positive+negative)/2, atol=1e-13)
    np.testing.assert_allclose(m[:,3,0], (positive-negative)/2, atol=1e-13)
    np.testing.assert_allclose(m[:,0,0], 0, atol=1e-13)


def test_import_and_reorder_touchstone(tmp_path):
    # Original instrument order is near+, far+, near-, far-.
    f = np.linspace(0, 7e9, 15)
    target = cascade.solve({"frequency_hz":f.tolist(),"segments":[{"delay_ps":[15,7]}]})
    perm = [0,2,1,3]
    file = tmp_path/"fixture.s4p"
    network.write(file,f,_s(target)[:,perm,:][:,:,perm],50)
    imported = {"file":str(file), "order":[1,3,2,4]}
    spec = {"segments":[{"delay_ps":[0,0]}, imported, imported.copy()]}
    r = cascade.solve(spec)
    double = cascade.solve({"frequency_hz":f.tolist(),"segments":[{"delay_ps":[30,14]}]})
    np.testing.assert_allclose(_s(r), _s(double), atol=1e-12)
    np.testing.assert_equal(r["frequency_hz"], f)
    assert len(r["segments"][1]["sha256"]) == 64
    half = cascade.solve(dict(spec,frequency_hz=f[::2].tolist()))
    np.testing.assert_allclose(_s(half), _s(double)[::2], atol=1e-12)
    middle = cascade.solve({"frequency_hz":[0,0.25e9],"segments":[imported]})
    assert middle["segments"][0]["interpolated"]
    np.testing.assert_allclose(_s(middle)[1], (_s(target)[0]+_s(target)[1])/2)
    with pytest.raises(ValueError,match="extrapolate"):
        cascade.solve(dict(spec,frequency_hz=[0,8e9]))


def test_example(monkeypatch):
    monkeypatch.chdir(ROOT)
    r = cascade.solve(json.loads((ROOT/"examples/cascade.json").read_text()))
    json.dumps(r, allow_nan=False)
    s = _s(r)
    assert np.linalg.svd(s,compute_uv=False).max() < 1+1e-12
    np.testing.assert_allclose(s,s.transpose(0,2,1),atol=1e-12)
    assert np.max(abs((network.T @ s @ network.T.T)[:,3,0])) > 0.01


@pytest.mark.parametrize("segments", [
    [], [None], [{"delay_ps":[-1,0]}], [{"delay_ps":[1]}], [{"delay_ps":[False,0]}],
    [{"pair":{},"delay_ps":[0,0]}], [{"pair":{},"order":[2,1,3,4]}],
    [{"file":"missing.s4p","order":[1,1,3,4]}], [{"file":"missing.s4p","reverse":True}],
])
def test_bad_sections(segments):
    with pytest.raises(ValueError):
        cascade.solve({"segments":segments})
