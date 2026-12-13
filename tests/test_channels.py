import json
from pathlib import Path
import numpy as np
import pytest
import skrf as rf
from emlab import network as net, timing, wave

F = np.arange(201)*1e8


def through(delays=(300,300), amp=1):
    s=np.zeros((len(F),4,4),complex)
    for i,d in enumerate(delays):
        s[:,i,i+2]=s[:,i+2,i]=amp*np.exp(-2j*np.pi*F*d*1e-12)
    return s


def test_mixed_against_skrf():
    rng=np.random.default_rng(10)
    s=(rng.normal(size=(201,4,4))+1j*rng.normal(size=(201,4,4)))/8
    n=rf.Network(f=F,f_unit="hz",s=s,z0=50)
    n.se2gmm(p=2)
    result,traces,m=net.analyze(F,s,50)
    np.testing.assert_allclose(m,n.s,atol=1e-13)
    assert result["reciprocity_error"]>0.01


def test_losses_masks_delay():
    s=through(amp=.5)
    s[:,0,0]=s[:,1,1]=.1
    s[:,2,2]=s[:,3,3]=.25
    result,t,m=net.analyze(F,s,50,6400,6,12)
    assert result["nyquist"]["group_delay_ps"]==pytest.approx(300)
    np.testing.assert_allclose(t["insertion_loss_dB"],6.020599913)
    np.testing.assert_allclose(t["return_loss_near_dB"],20)
    np.testing.assert_allclose(t["return_loss_far_dB"],12.041199827)
    assert result["return_mask"]["passed"] and not result["insertion_mask"]["passed"]


def test_skew_conversion():
    s=through((305,295))
    result,t,m=net.analyze(F,s,50)
    np.testing.assert_allclose(abs(m[:,3,0]),np.abs(np.sin(np.pi*F*10e-12)),atol=1e-13)
    assert result["max_singular_value"]==pytest.approx(1.)


def test_mask_breakpoint_between_samples():
    mask={"frequency_Hz":[0,1.25e9,20e9],"max_il_dB":[8,5,8],"min_rl_dB":[10,10,10]}
    r,_,_=net.analyze(F,through(amp=.5),50,mask=mask)
    assert r["insertion_mask"]["frequency_Hz"]==1.25e9
    assert not r["insertion_mask"]["passed"]
    assert r["return_mask"]["passed"]


def test_roundtrip(tmp_path):
    s=through((300,312))
    p=tmp_path/"input.s4p"
    net.write(p,F,s[:,[0,2,1,3]][:,:,[0,2,1,3]],50)
    f,recovered,z=net.read(p,[1,3,2,4])
    np.testing.assert_allclose(recovered,s,atol=1e-13)
    with pytest.raises(ValueError):
        net.read(p,[1,2,2,4])
    with pytest.raises(ValueError):
        net.analyze(f[::-1],s,z)


def test_loaded_matched_through(tmp_path):
    p=tmp_path/"ideal.s4p"
    net.write(p,F,through((0,0)),50)
    f,h,offset=timing.transfer({"file":str(p),"source_ohm":34,"load_ohm":80})
    np.testing.assert_allclose(h,1)
    assert offset==0


def test_sampling_and_deskew():
    spec={"rate_mtps":6400,"rise_ps":30,"strobe":{"delay_ps":550},
          "data":{"DQ0":{"delay_ps":550},"DQ1":{"delay_ps":610}},
          "setup_ps":22,"hold_ps":10}
    result,_=timing.evaluate(spec)
    assert result["ui_ps"]==156.25
    assert result["strobe_delay_ps"]==pytest.approx(550,abs=.02)
    assert result["data"]["DQ0"]["left_open_ps"]==pytest.approx(78.125,abs=1.3)
    assert not result["within_budget"]
    spec["training_ps"]=result["shared_sample_adjustment"]["center_adjust_ps"]
    assert timing.evaluate(spec)[0]["within_budget"]
    spec["data"]["DQ1"]["delay_ps"]+=156.25
    assert not timing.evaluate(spec)[0]["within_budget"]


def test_full_wave_refinement():
    spec=json.loads(Path("examples/wave.json").read_text())
    values=[]
    for n in (1,2,4):
        spec["cells"]=[n,n,9*n]
        result=wave.solve(spec)
        values.append(result["max_complex_error"])
    assert values[0]>values[1]>values[2]
    assert values[-1]<0.001 and result["max_abs_reflection"]<0.001
    assert result["reciprocity_error"]<1e-9 and result["energy_error"]<1e-5


def test_phase_search_recovers_closed_sample():
    spec = {"rate_mtps":6400,"rise_ps":30,"strobe":{"delay_ps":0},
            "data":{"DQ0":{"delay_ps":87}},"setup_ps":10,"hold_ps":10}
    first,_ = timing.evaluate(spec)
    assert not first["within_budget"]
    spec["training_ps"] = first["phase_sweep"]["best_adjust_ps"]
    assert timing.evaluate(spec)[0]["within_budget"]


def test_adjacent_aggressor(tmp_path):
    p=tmp_path/"coupled.s4p"
    s=through((0,0),.75)
    s[:,2,1]=s[:,1,2]=.2
    net.write(p,F,s,50)
    quiet={"file":str(p),"mode":"positive"}
    noisy=dict(quiet,aggressors=[{"file":str(p),"mode":"fext_to_positive","shift_bits":13}])
    r,_=timing.evaluate({"rate_mtps":6400,"rise_ps":35,"strobe":{"delay_ps":0},
                         "data":{"quiet":quiet,"active":noisy}})
    assert r["data"]["quiet"]["eye_height_at_sample"]-r["data"]["active"]["eye_height_at_sample"]==pytest.approx(.4,abs=.03)
