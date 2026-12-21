import numpy as np
import pytest
import skrf as rf

from benchmarks.vna_ports import compare,load_gamma,reduce_ports
from benchmarks.lpddr5_strobes import trim


def test_reduction_against_independent_impedance_elimination():
    rng=np.random.default_rng(18)
    a=rng.normal(size=(4,5,5))
    z=a@a.transpose(0,2,1)*10+np.eye(5)*12
    s=rf.network.z2s(z,z0=50)
    loads={0:load_gamma(25),2:load_gamma("short"),3:load_gamma(50)}
    keep=[4,1]
    ix=list(loads)
    expected=z[:,keep][:,:,keep]-z[:,keep][:,:,ix]@np.linalg.solve(
        z[:,ix][:,:,ix]+np.diag([25,0,50]),z[:,ix][:,:,keep])
    np.testing.assert_allclose(reduce_ports(s,keep,loads),rf.network.z2s(expected,z0=50),atol=1e-12)
    with pytest.raises(ValueError):
        reduce_ports(s,keep,{})
    with pytest.raises(ValueError):
        reduce_ports(s,[4,4,1],loads)
    with pytest.raises(ValueError):
        reduce_ports(np.eye(2)[None],[0],{1:load_gamma("open")})


def test_mapped_differential_path(tmp_path):
    f=np.arange(1,5)*1e9
    s=np.zeros((4,5,5),complex)
    s[:,0,2]=s[:,2,0]=s[:,1,3]=s[:,3,1]=.7
    reference=s[:,[1,3,0,2]][:,:,[1,3,0,2]]
    rf.Network(f=f,f_unit="Hz",s=s,z0=50).write_touchstone(str(tmp_path/"model"))
    rf.Network(f=f,f_unit="Hz",s=reference,z0=50).write_touchstone(str(tmp_path/"measured"))
    spec=dict(simulation=str(tmp_path/"model.s5p"),measurement=str(tmp_path/"measured.s4p"),
              ports=[2,4,1,3],default_load=50,
              terms={"SDD21":dict(drive=[3,1],receive=[4,2],kind="through")})
    result=compare(spec,tmp_path/"report")
    assert all(x["status"]=="PASS" for x in result["checks"])
    spec["ports"]=[2,3,1,4]
    assert any(x["status"]=="FAIL" for x in compare(spec,tmp_path/"bad")["checks"])


def test_cut_bent_path_only_once():
    cuts=[(("terminal","F"),1,0,.1),(("terminal","B"),2,3,.1)]
    spans=[((1,-1),(1,1)),((1,1),(2,2)),((2,4),(2,2))]
    edges=[("a","via1",2,"F",.1),("via1","bend",2**.5,"B",.1),("b","bend",2,"B",.1)]
    trimmed,_=trim(edges,spans,cuts,(0,0,3,3),"example")
    assert len(trimmed)==2 and all(e[2]==1 for e in trimmed)
    with pytest.raises(ValueError):
        trim(edges+[("via1","c",1,"F",.1)],spans+[None],cuts,(0,0,3,3),"example")
