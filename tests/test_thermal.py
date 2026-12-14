import json
from pathlib import Path
import numpy as np
import pytest
from skfem import MeshTet
from emlab.thermal import conduct
from emlab.__main__ import run,arguments


def test_conduction_slab():
    m=MeshTet.init_tensor(np.linspace(0,10,21),np.arange(3),np.arange(3))
    p=m.p.T
    clamp=(p[:,0]==0)|(p[:,0]==10)
    heat=np.full(m.nelements,1/m.nelements)
    opt=dict(conductivity_W_mK=100,ambient_C=20,
             transient=dict(dt_s=.1,steps=60,volumetric_heat_capacity_J_m3K=1e6))
    t,r,history=conduct(p,m.t.T,heat,opt,clamp)
    # Uniformly heated rod, ends isothermal. Rise = power * length / (8 k A).
    assert t.max()==pytest.approx(20+0.01/(8*100*4e-6),rel=.005)
    assert r["anchor_heat_W"]==pytest.approx(1)
    assert r["relative_heat_balance"]<1e-9
    assert np.all(np.diff(np.array(history)[:,1])>=-1e-9)
    assert history[-1][1]==pytest.approx(t.max())
    with pytest.raises(ValueError,match="ambient terminal"):
        conduct(p,m.t.T,heat,opt,np.zeros(len(p),bool))


def test_uniform_film_balance():
    m=MeshTet.init_tensor(*[np.arange(2)]*3)
    heat=np.full(m.nelements,1/m.nelements)
    _,r,_=conduct(m.p.T,m.t.T,heat,dict(conductivity_W_mK=390,ambient_C=25,
        effective_h_W_m2K=1000),np.zeros(m.nvertices,bool))
    assert r["film_heat_W"]==pytest.approx(1.)
    assert r["anchor_heat_W"]==0


def test_transfer(tmp_path):
    run(arguments(["solid","examples/thermal.json","-o",str(tmp_path)]))
    r=json.loads((tmp_path/"summary.json").read_text())
    assert r["thermal"]["copper_heat_W"]==pytest.approx(r["copper_loss_W"])
    assert 25<r["thermal"]["end_peak_C"]<r["thermal"]["steady_peak_C"]
    assert len((tmp_path/"thermal.csv").read_text().splitlines())==102
    assert '"temperature":' in (tmp_path/"report.html").read_text(encoding="utf8")


def feedback_loop():
    spec=json.loads(Path("examples/board_loop.json").read_text())
    settings=json.loads(Path("examples/feedback.json").read_text())["thermal"]
    spec["loads"][0]["current_A"]=2.
    settings.update(ambient_C=20,effective_h_W_m2K=0)
    return dict(spec,thermal=settings,contact_mode="through")


def test_feedback_against_heated_loop():
    from emlab.solid import solve
    # Two 100 mm rods. For one rod, T'' + beta? (T - Tref + 1/alpha) = 0.
    # Both ends are at Tref, sides are insulated, current is constant.
    spec=feedback_loop()
    a=spec["thermal"]["feedback"]["alpha_per_K"]
    area=.035*2e-6
    rho=spec["rho_ohm_m"]
    u=.05*2/area*np.sqrt(rho*a/390)
    expected_rise=(1/np.cos(u)-1)/a
    expected_R=2*.1*rho/area*np.tan(u)/u
    errors=[]
    for pitch in (2,1):
        result=solve(dict(spec,mesh_mm=pitch))
        thermal=result["thermal"]
        errors.append(np.abs([thermal["steady_peak_C"]-20-expected_rise,result["loop_ohm"]-expected_R]))
        assert max(result["checks"].values())<1e-6
        assert thermal["anchor_heat_W"]==pytest.approx(4*expected_R,rel=1e-4)
    assert np.all(errors[1]<errors[0])
    assert thermal["steady_peak_C"]-20==pytest.approx(expected_rise,rel=5e-5)
    assert result["loop_ohm"]==pytest.approx(expected_R,rel=5e-5)


def test_feedback_fields_and_contacts(tmp_path):
    import meshio
    from emlab.solid import solve
    spec=feedback_loop()
    spec["contact_ohm"]={"J1.1":.001,"J2.2":.002}
    spec["thermal"]["ambient_C"]=25
    r=solve(spec,tmp_path)
    t=r["thermal"]
    feedback=t["feedback"]
    last=feedback["trace"][-1]
    assert 2<=feedback["iterations"]<=feedback["max_iterations"]
    assert last["temperature_residual_K"]<=feedback["temperature_tolerance_K"]
    assert last["voltage_change_V"]<=feedback["voltage_tolerance_V"]
    assert t["copper_heat_W"]==pytest.approx(r["copper_loss_W"])
    assert r["loss_W"]-t["copper_heat_W"]==pytest.approx(.012)
    assert r["source"]["power_W"]-r["loads"]["U1"]["power_W"]==pytest.approx(r["loss_W"])
    assert last["copper_loss_W"]>feedback["trace"][0]["copper_loss_W"]
    m=meshio.read(tmp_path/"solid.vtu")
    cells=m.cells_dict["tetra"]
    temp=m.point_data["steady_C"].reshape(-1)[cells].mean(axis=1)
    rho=m.cell_data_dict["rho_ohm_m"]["tetra"].reshape(-1)
    assert rho.max()>1.1*rho.min()
    np.testing.assert_allclose(rho/spec["rho_ohm_m"],1+.00393*(temp-20),rtol=0,
                               atol=.00393*feedback["temperature_tolerance_K"])
    np.testing.assert_allclose([rho.min(),rho.max()],r["rho_range_ohm_m"])


def test_feedback_cli(tmp_path):
    run(arguments(["solid","examples/feedback.json","-o",str(tmp_path)]))
    result=json.loads((tmp_path/"summary.json").read_text())
    t=result["thermal"]
    assert 100<t["steady_peak_C"]<110
    assert t["film_heat_W"]+t["anchor_heat_W"]==pytest.approx(result["copper_loss_W"])
    assert abs(result["vias"]["via1"]["current_A"])==pytest.approx(5)
    assert '"resistivity":' in (tmp_path/"report.html").read_text(encoding="utf8")


def test_feedback_rejects_unconverged_or_invalid(tmp_path):
    from emlab.solid import solve
    spec=feedback_loop()
    opt=spec["thermal"]["feedback"]
    opt["max_iterations"]=2
    for key in ("voltage_tolerance_V","temperature_tolerance_K"):
        prev=opt[key]
        opt[key]=1000.
        with pytest.raises(ValueError,match="did not converge"):
            solve(spec,tmp_path)
        assert not (tmp_path/"solid.vtu").exists()
        opt[key]=prev
    opt["reference_C"]=1000.
    with pytest.raises(ValueError,match="Nonphysical resistivity"):
        solve(spec)
    spec["thermal"]["transient"]={}
    with pytest.raises(ValueError,match="steady analysis"):
        solve(spec)
