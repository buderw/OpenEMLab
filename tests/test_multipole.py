from pathlib import Path
import json
import numpy as np
import pytest
from emlab.multipole import solve,_operator


def example():
    return json.loads(Path("examples/multipole.json").read_text())


def test_example(tmp_path):
    r=solve(example(),tmp_path)
    assert r["max_direct_error_V"]<.003
    assert r["near_pairs"]<r["spheres"]**2 and r["far_translations"]>0
    C=np.array(r["capacitance_pF"])
    np.testing.assert_allclose(C,C.T,atol=1e-9)
    assert C[1,0]<0 and min(np.linalg.eigvalsh(C))>0
    assert solve(dict(example(),opening=.2))["max_direct_error_V"]<r["max_direct_error_V"]


def test_isolated():
    s=dict(groups=[dict(name="G",radius_mm=.5,centers_mm=[[0,0,0]])],depth=2)
    r=solve(s)
    assert r["capacitance_pF"][0][0]==pytest.approx(4*np.pi*8.8541878128e-12*.5e9)


def test_operator_3d():
    rng=np.random.default_rng(20)
    p=rng.uniform(0,5,(80,3))
    radius=.01*np.ones(len(p))
    A,_,_=_operator(p,radius,4,.5)
    x,y=rng.normal(size=(2,len(p)))
    assert x@(A@y)==pytest.approx(y@(A@x))
    direct=np.linalg.norm(p[:,None,:]-p[None,:,:],axis=2)
    np.fill_diagonal(direct,.01)
    assert max(abs(A@x-(1/direct)@x))<.3


def test_reject():
    spec=example()
    spec["groups"][0]["radius_mm"]=1
    with pytest.raises(ValueError):
        solve(spec)
