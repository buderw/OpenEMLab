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
