import json
from pathlib import Path
import numpy as np
import pytest
from scipy.special import ndtr
from emlab.eye import mask, statistics
from emlab.timing import evaluate, response


def test_mask_interpolation_and_contact():
    t=np.arange(-10.,11.)
    rows=np.array([1-abs(t)/10, -1+abs(t)/10])
    bits=np.array([1,0])
    cfg=dict(left_ps=-2.5,right_ps=1.25,low=-.5,high=.4)
    r,_=mask(cfg,t,rows,bits)
    assert r["passed"]
    assert r["min_vertical_margin"]==pytest.approx(.25)
    assert r["left_slack_ps"]==pytest.approx(2.5)
    assert r["right_slack_ps"]==pytest.approx(3.75)
    r,_=mask(dict(cfg,right_ps=5),t,rows,bits)
    assert not r["passed"] and r["violating_bits"]==1
    assert r["worst_bit_index"]==1


def test_mask_all_bits():
    t=np.arange(-10.,11.)
    bits=np.arange(180)%2
    eye=np.tile(bits[:,None]*2.-1,(1,len(t)))
    eye[-1,10]=0
    r,_=mask(dict(left_ps=-1,right_ps=1,low=-.3,high=.3),t,eye,bits)
    assert not r["passed"] and r["worst_bit_index"]==179


def test_error_probability_gaussian_tails():
    t=np.linspace(-100,100,257)
    bits=np.array([1,0])
    eye=np.stack([np.ones_like(t),-np.ones_like(t)])
    for jitter in (0,2,6):
        r,c=statistics(dict(noise_rms=.2,jitter_rms_ps=jitter),t,eye,bits)
        assert r["estimated_ber"]==pytest.approx(ndtr(-5))
        assert r["target_met"]
        assert c["contour_open"][32]
        expected=[(ndtr((v-1)/.2)+ndtr((-1-v)/.2))/2 for v in c["thresholds"]]
        np.testing.assert_allclose(np.array(c["ber"])[:,32],expected,rtol=1e-10)


def test_jitter_effect_on_linear_slope():
    # Additive Gaussian jitter on a linear ramp maps to independent voltage noise.
    t=np.linspace(-100,100,1025)
    eye=np.array([.4+.04*t,-.4-.04*t])
    cfg=dict(noise_rms=.1,jitter_rms_ps=5)
    r,_=statistics(cfg,t,eye,np.array([1,0]))
    reference=ndtr(-.4/np.hypot(.1,5*.04))
    assert r["estimated_ber"]==pytest.approx(reference,rel=.001)


def test_asymmetric_edges_and_dc():
    def trace(fall):
        return response(dict(delay_ps=0,fall_ps=fall),np.array([1.,0]),200.,30.,256,set(),{})[0]
    y=trace(50.)
    assert np.mean(y)==pytest.approx(0,abs=1e-12)
    assert y[12]==pytest.approx(trace(30.)[12],abs=1e-10)
    assert abs(y[268])<abs(trace(30.)[268])
    assert y[288]==pytest.approx(-.8,abs=.001)


def test_timing_output():
    spec=json.loads(Path("examples/eye.json").read_text())
    # Keep the test independent of generated network files.
    spec["strobe"]=dict(delay_ps=15)
    spec["data"]=dict(good=dict(delay_ps=15),bad=dict(delay_ps=90,fall_ps=45))
    result,eyes=evaluate(spec)
    assert result["data"]["good"]["mask"]["passed"]
    assert not result["mask_passed"] and not result["ber_target_met"]
    assert result["worst_estimated_ber"]>.01
    assert len(eyes["good"]["statistics"]["bathtub_log10"])==65
    json.dumps([result,eyes],allow_nan=False)


@pytest.mark.parametrize("cfg",[dict(noise_rms=0),dict(noise_rms=.1,jitter_rms_ps=8),
                                dict(noise_rms=.2,target_ber=1e-14)])
def test_reject_bad_settings(cfg):
    with pytest.raises(ValueError):
        statistics(cfg,np.linspace(-100,100,257),np.ones((2,257)),np.array([1,0]))
