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
    with pytest.raises(ValueError):
        solve(dict(spec,thickness_mm=.035))
