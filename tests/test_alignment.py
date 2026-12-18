import numpy as np
import pytest
from emlab import linefit, mtrl, twoline


def test_delay_uses_only_lower_band():
    f=np.arange(1,101)*1e8
    ref=np.ones((len(f),2,2),complex)
    y=ref.copy()
    y[:,1,0]=np.exp(-2j*np.pi*f*60e-12)
    y[f>4e9,1,0]*=np.exp(.3j)
    err,audit=linefit.delay_check(f,y,ref,[1e8,4e9])
    assert audit["delay_ps"]==pytest.approx(60.)
    np.testing.assert_allclose(err[f>4e9],-np.rad2deg(.3),atol=1e-10)
    assert audit["upper_adjusted_phase_MAE_deg"]==pytest.approx(np.rad2deg(.3))
    with pytest.raises(ValueError,match="four"):
        linefit.delay_check(f,y,ref,[1e8,10e9])


def test_ideal_step_network_conserves_power():
    f=np.linspace(1e8,10e9,51)
    g=2j*np.pi*f/1.6e8
    r,t=mtrl.stepped_network(f,.02,g,np.full_like(f,50),g,np.full_like(f,80),
                             2.,1.,dict(er=4.,height_mm=1.))
    np.testing.assert_allclose(abs(r)**2+abs(t)**2,1,atol=1e-12)
    with pytest.raises(ValueError,match="width ratio"):
        mtrl.stepped_network(f,.02,g,50,g,80,4.,1.,dict(er=4.,height_mm=1.))


def test_effective_stack_freezes_above_fit():
    f=np.arange(1,101)*1e8
    base=dict(kind="stripline",er=3.6,tan_delta=.004,width_mm=.15,gap_mm=.16,
              height_mm=.2,top_height_mm=.2,thickness_mm=.02,rho_ohm_m=1.724e-8,
              dielectric_model="wideband",reference_hz=1e9,cells_per_height=8)
    rough=dict(model="huray",surface_ratio=1.3,radius_um=.4)
    true=dict(base,er=3.77,tan_delta=.005,trace_roughness=rough,plane_roughness=rough)
    g,z=linefit.simulate(true,f,1.)
    target=g.copy()
    target[f>6e9]*=1.3
    long=np.zeros((len(f),2,2),complex)
    long[:,0,0]=(z-100)/(z+100)
    cfg=dict(band_hz=[5e8,6e9],rise_ps=180,window_ps=[500,1200],height_mm=.2,
             thickness_mm=.02,radius_um=.4,mesh_levels=[12])
    pred,fit=linefit.calibrate(base,f,target,long,50,cfg)
    np.testing.assert_allclose(pred,g,rtol=1e-5)
    assert fit["model"]["trace_roughness"]["surface_ratio"]==pytest.approx(1.3,rel=1e-3)
    assert fit["fixed_fit_mesh_check"][0]["cells_per_height"]==12
    with pytest.raises(ValueError,match="stable"):
        linefit.calibrate(base,f,target,long,50,dict(cfg,window_ps=[-1,10]))


def test_grid_length_guard():
    with pytest.raises(ValueError,match="grid"):
        twoline.extract(np.arange(1,10)*1e7,np.ones((8,2,2)),np.ones((8,2,2)),.3,4.)
