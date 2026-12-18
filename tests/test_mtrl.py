from pathlib import Path
import json
import numpy as np
import pytest
import skrf as rf
from scipy.constants import c

from emlab import mtrl, network, pair, twoline


def test_multiline_calibration(tmp_path):
    f=np.linspace(1e8,7e9,71)
    g=1+2j*np.pi*f*1.8/c
    def save(name,a,b):
        path=tmp_path/name
        s=np.empty((len(f),2,2),complex)
        s[:,0,0]=s[:,1,1]=a
        s[:,1,0]=s[:,0,1]=b
        def launch(length,ratio):
            r,t=mtrl.step(g,ratio,length)
            return rf.Network(f=f,f_unit="hz",s=np.array([[r,t],[t,r]]).transpose(2,0,1),z0=50)
        n=launch(.009,1.22)**rf.Network(f=f,f_unit="hz",s=s,z0=50)**launch(.008,.82)
        n.write_touchstone(str(path))
        return dict(file=str(path)+".s2p")
    lines=[dict(save(f"line{i}",0,np.exp(-g*x*.001)),length_mm=x)
           for i,x in enumerate([0,4,12,27])]
    a,b=mtrl.step(g,1.6,.021)
    cfg=dict(lines=lines,short=save("short",-1,0),dut=save("step",a,b),
             band_hz=[1e8,7e9],effective_er_estimate=3.24)
    with pytest.warns(Warning,match="switch terms"):
        _,gamma,s=mtrl.calibrate(cfg)
    np.testing.assert_allclose(gamma,g,atol=1e-7)
    np.testing.assert_allclose(s[:,0,0],a,atol=1e-8)
    np.testing.assert_allclose(s[:,1,0],b,atol=1e-8)
    with pytest.raises(ValueError,match="increasing"):
        mtrl.calibrate(dict(cfg,lines=lines[::-1]))


def test_material_recovery():
    f=np.linspace(1e9,5e9,12)
    model=dict(height_mm=.3,thickness_mm=.02,er=3.8,tan_delta=.012,
               dispersion="kirschning",cells_per_height=6)
    g,_,_=mtrl.line(model,.6,f)
    fit=mtrl.fit_material(dict(model,er=4.,tan_delta=.02),.6,f,g,[1e9,3e9])
    for k in ("er","tan_delta"):
        assert fit[k]==pytest.approx(model[k],rel=1e-4)
    with pytest.raises(ValueError,match="unused"):
        mtrl.fit_material(model,.6,f,g,[1e9,6e9])


def test_pair_with_common_launches(tmp_path):
    cfg=json.loads(Path("examples/pair.json").read_text())
    for key in ("start_hz","stop_hz","points","length_mm"):
        cfg.pop(key)
    settings=dict(pair=cfg,effective_er_estimate=3.)
    f=np.linspace(1e8,9e9,91)
    for name,length in [("short",21),("long",81)]:
        r=pair.solve(dict(cfg,length_mm=length,frequency_hz=f.tolist()))
        s=np.array(r["s_real"])+1j*np.array(r["s_imag"])
        path=tmp_path/(name+".s4p")
        network.write(path,f,s,50)
        settings[name]=dict(file=str(path),length_mm=length)
    result=twoline.solve(settings,tmp_path)
    assert result["Attenuation MAE dB/cm"]<1e-8
    assert result["Phase delay MAE ps/mm"]<1e-8
    with pytest.raises(ValueError,match="finer"):
        twoline.extract(f,None,None,3.,4.)


def test_fixture_cancellation():
    f=np.linspace(1e8,8e9,100)
    g=.5+2j*np.pi*f*1.7/c
    def section(length,ratio):
        a,b=mtrl.step(g,ratio,length)
        return rf.Network(f=f,f_unit="hz",s=np.array([[a,b],[b,a]]).transpose(2,0,1),z0=50)
    def assembled(length):
        return (section(.008,1.4)**section(length,.88)**section(.005,.77)).s
    actual,_,_=twoline.extract(f,assembled(.01),assembled(.08),.07,2.9)
    np.testing.assert_allclose(actual,g,atol=1e-9)
    mid=twoline.interpolate(assembled(.01),assembled(.08),actual*.07,.4)
    np.testing.assert_allclose(mid,assembled(.038),atol=1e-9)
