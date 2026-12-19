import json
from pathlib import Path
import numpy as np
import pytest
import skrf as rf
from emlab import planarfilter
from emlab.board import Board


def example():
    return json.loads(Path("examples/planarfilter.json").read_text())


@pytest.mark.parametrize("n",[4,5])
def test_filter(tmp_path,n):
    s=dict(example(),order=n)
    r=planarfilter.solve(s,tmp_path)
    network=rf.Network(str(tmp_path/"filter.s2p"))
    assert network.f[200]==pytest.approx(s["cutoff_hz"])
    assert abs(network.s[200,1,0])**2==pytest.approx(.5)
    assert min(abs(network.s[:200,1,0])**2)>.5
    np.testing.assert_allclose(network.s[:,1,0],network.s[:,0,1])
    np.testing.assert_allclose(network.s.conj().transpose(0,2,1)@network.s,
                               np.tile(np.eye(2),(801,1,1)),atol=1e-12)
    board=Board(dict(board=tmp_path/"filter.kicad_pcb")).build({"RF","GND"})
    trace=board.copper["RF","F.Cu"]
    assert trace.area==pytest.approx(sum(a["width_mm"]*a["length_mm"] for a in r["sections"]),rel=1e-5)
    for i,section in enumerate(r["sections"]):
        assert section["impedance_ohm"]==pytest.approx(20 if i%2 else 100)
        beta=2*np.pi*network.f[200]*np.sqrt(section["effective_er"])/planarfilter.C
        assert section["phase_rad"]==pytest.approx(beta*section["length_mm"]*.001)


def test_uniform():
    phi=np.linspace(0,1,101)
    r,t,q=planarfilter._network([50,50],[.25,.75],phi,50)
    np.testing.assert_allclose(t,np.exp(-1j*phi))
    assert np.max(abs(r))+np.max(abs(q))<1e-12


@pytest.mark.parametrize("key,v",[("min_width_mm",.8),("cutoff_hz",0),("low_ohm",60),("order",1)])
def test_invalid(key,v):
    with pytest.raises(ValueError):
        planarfilter.solve({**example(),key:v})
