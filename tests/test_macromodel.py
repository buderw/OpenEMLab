import json
import numpy as np
import pytest
from emlab import macromodel,network


def channel(tmp_path,gain=.83):
    """Four matched ports with a single low-pass pole on each uncoupled leg."""
    f=np.linspace(0,4e9,41)
    a=np.eye(4)[[2,3,0,1]]
    s=gain*a[None,:,:]/(1+1j*f[:,None,None]/1e9)
    file=tmp_path/"fixture.s4p"
    network.write(file,f,s,50)
    return dict(file=str(file),real_poles=1,complex_pairs=0),f,s


def test_replay_and_spice(tmp_path):
    spec,f,s=channel(tmp_path)
    model=macromodel.solve(spec,tmp_path)
    assert model["passive"] and not model["enforcement_applied"]
    assert model["state_count"]==4
    assert model["peak_complex_error"]<1e-10
    state=json.loads((tmp_path/"state.json").read_text())
    np.testing.assert_allclose(macromodel.frequency_response(state,f),s,atol=1e-11)
    # Held-out frequencies between fit samples.
    extra=f[:-1]+50e6
    expected=.83/(1+1j*extra/1e9)
    np.testing.assert_allclose(macromodel.frequency_response(state,extra)[:,2,0],expected,atol=1e-10)
    t=np.arange(401)*5
    incident=np.zeros((len(t),4))
    incident[:,0]=1
    y=macromodel.replay(state,dict(time_ps=t,incident=incident))
    np.testing.assert_allclose(y[:,2],.83*(1-np.exp(-2*np.pi*t*.001)),atol=1e-10)
    np.testing.assert_allclose(y[:,[0,1,3]],0,atol=1e-10)
    spice=(tmp_path/"model.cir").read_text()
    assert ".SUBCKT OpenEMLab4 p1 p1_ref p2 p2_ref p3 p3_ref p4 p4_ref" in spice
    assert ".ENDS OpenEMLab4" in spice
    assert (tmp_path/"report.html").is_file()
    assert len((tmp_path/"sweep.csv").read_text().splitlines())==42


def test_passivity_correction(tmp_path):
    spec,*_=channel(tmp_path,1.08)
    raw=macromodel.solve(dict(spec,enforce=False))
    assert not raw["passive"] and raw["violation_bands_after_Hz"]
    fixed=macromodel.solve(spec,tmp_path)
    assert fixed["passive"] and fixed["enforcement_applied"]
    assert fixed["peak_complex_error"]>=.079
    state=json.loads((tmp_path/"state.json").read_text())
    sigma=np.linalg.svd(macromodel.frequency_response(state,np.linspace(0,1e10,501)),compute_uv=False)
    assert sigma.max()<=1+1e-8


def test_rejections(tmp_path):
    spec,f,s=channel(tmp_path)
    with pytest.raises(ValueError,match="order"):
        macromodel.solve(dict(spec,real_poles=25))
    s[:,0,2]=0
    network.write(spec["file"],f,s,50)
    with pytest.raises(ValueError,match="reciprocal"):
        macromodel.solve(spec)
    state=dict(A=np.eye(4),B=np.eye(4),C=np.eye(4),D=np.zeros((4,4)))
    with pytest.raises(ValueError,match="stable"):
        macromodel.frequency_response(state,[0])
    state["A"]=-np.eye(4)
    with pytest.raises(ValueError,match="equally"):
        macromodel.replay(state,dict(time_ps=[0,1,3],incident=np.zeros((3,4))))
