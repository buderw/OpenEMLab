"""Variable differential bank sizes and independent Touchstone round trips."""
import csv
import json
from pathlib import Path

import numpy as np
import pytest
import skrf as rf

from emlab import bankio, osfp
from emlab.__main__ import arguments, run


def example():
    return json.loads(Path("examples/channels.json").read_text())


@pytest.mark.parametrize("n",[1,3,12,17])
def test_coupled_exports(tmp_path,n):
    settings=dict(example(),lanes=n,points=3,z0_ohm=45.)
    r=osfp.solve(settings,tmp_path)
    full=rf.Network(str(tmp_path/f"channel.s{4*n}p"))
    dd=rf.Network(str(tmp_path/f"differential.s{2*n}p"))
    assert full.s.shape==(3,4*n,4*n)
    assert np.all(full.z0==45) and np.all(dd.z0==90)
    t=(np.eye(4*n)[::2]-np.eye(4*n)[1::2])/np.sqrt(2.)
    np.testing.assert_allclose(dd.s,t@full.s@t.T,atol=1e-12)
    assert len(r["lanes"])==n
    assert ("PSNEXT_dB" in r["lanes"][0]["nyquist"])==(n>1)
    for i,row in enumerate(r["lanes"]):
        indices=np.array([2*i,2*i+1,2*i+2*n,2*i+2*n+1])
        assert row["ports"]==(indices+1).tolist()
        lane=rf.Network(str(tmp_path/f"lane{i+1}.s4p"))
        np.testing.assert_allclose(lane.s,full.s[:,indices,:][:,:,indices],atol=1e-12)
    with (tmp_path/"ports.csv").open() as stream:
        rows=list(csv.DictReader(stream))
    assert len(rows)==4*n and rows[2*n]["end"]=="far"
    with (tmp_path/"crosstalk.csv").open() as stream:
        assert len(list(csv.DictReader(stream)))==n*(n-1)*3


def test_three_lane_hybrid(tmp_path):
    spec=json.loads(Path("examples/hybrid_local.json").read_text())
    spec["lanes"]=3
    section=spec["sections"][0]
    section["nets"]=section["nets"][:3]
    section["bounds_mm"][-1]=5.48
    result=osfp.solve(spec,tmp_path)
    assert result["port_count"]==12 and result["via_mesh_check"]["windows"]==1
    assert (tmp_path/"channel.s12p").is_file()
    assert len(result["sections"][1]["details"]["via_convergence"]["history"])>=3


def test_reverse_map_and_assembly(tmp_path):
    f=np.arange(1,4)*1e9
    x=osfp._demo(f,50.,3)
    order=list(range(12,0,-1))
    path=tmp_path/"sample.s12p"
    bankio.write(path,f,x[:,::-1,::-1],50)
    section=dict(type="touchstone",file=str(path),order=order)
    spec=dict(lanes=3,baud_GBd=4,sections=[section,section])
    out=tmp_path/"result"
    result=osfp.solve(spec,out)
    _,s,_=bankio.read(dict(file=out/result["channel_file"],order=list(range(1,13))),None,50.)
    np.testing.assert_allclose(s,bankio.cascade(x,x),atol=1e-12)
    spec["sections"]=[dict(section,order=order[:8])]
    with pytest.raises(ValueError,match="12 unique"):
        osfp.solve(spec,out)


def test_channels_alias_protects_inputs(tmp_path):
    path=tmp_path/"channel.s12p"
    path.write_text("keep")
    spec=dict(lanes=3,baud_GBd=4,sections=[dict(type="touchstone",file=str(path),order=list(range(1,13)))])
    source=tmp_path/"study.json"
    source.write_text(json.dumps(spec))
    with pytest.raises(ValueError,match="preserve inputs"):
        run(arguments(["channels",str(source),"-o",str(tmp_path)]))
    assert path.read_text()=="keep"


@pytest.mark.parametrize("bad",[False,0,2.5,1025])
def test_invalid_lane_count(tmp_path,bad):
    with pytest.raises(ValueError,match="lanes"):
        osfp.solve(dict(example(),lanes=bad),tmp_path)


def test_large_bank_and_batch_invariance(tmp_path,monkeypatch):
    from emlab import bundle
    spec=dict(example(),lanes=32,points=3)
    result=osfp.solve(spec,tmp_path)
    assert result["port_count"]==128
    assert result["sections"][0]["details"]["mesh"]["nodes"]*64>4_000_000
    assert (tmp_path/"channel.s128p").is_file()
    small=dict(spec["sections"][0],lanes=5,frequency_hz=[1e9,10e9])
    first=bundle.solve(small)
    field=bundle._field
    monkeypatch.setattr(bundle,"_field",lambda *a:field(*a,batch=10))
    second=bundle.solve(small)
    for k in ("s_real","s_imag","c_vacuum_f_per_m","c_f_per_m"):
        np.testing.assert_allclose(first[k],second[k],rtol=1e-10,atol=1e-14)
