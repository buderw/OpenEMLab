import json
from pathlib import Path

import numpy as np
import pytest

from emlab import bankmesh, osfp

F=np.array([1.,2.,3.])*1e9
LABELS=list("ABCDEFGH")


def channel():
    a=np.zeros((3,32,32),complex)
    a[:,:16,16:]=a[:,16:,:16]=.8*np.eye(16)
    return a


def example():
    return json.loads(Path("examples/hybrid_local.json").read_text())


def test_bidirectional_peaks():
    a=osfp.modes(channel())
    b=a.copy()
    b[1,15,10]+=.03j
    b[0,0,15]+=.04
    b[2,31,9]+=.05
    b[:,3,11]*=np.exp(-2j*np.pi*F*2e-12)
    changes=bankmesh.peaks(F,b,a,LABELS)
    assert changes["NEXT"]==dict(value=.03,driven="C",observed="H",drive_end="far",
                                output_end="far",frequency_Hz=2e9)
    assert changes["FEXT"]["value"]==.04
    assert changes["FEXT"]["output_end"]=="near"
    assert changes["conversion"]["observed"]=="H"
    assert changes["delay_ps"]["value"]==pytest.approx(2.)
    assert changes["delay_ps"]["driven"]=="D"
    assert len(bankmesh.failures(changes,example()["via_convergence"]["limits"]))==5
    b[1,3,11]=0
    with pytest.raises(ValueError,match="delay"):
        bankmesh.peaks(F,a,b,LABELS)


def test_policy_rejections():
    cfg=example()["via_convergence"]
    section=dict(type="cutout")
    for change in (dict(required_changes=True),dict(target_mm=0),dict(limits={}),dict(max_passes=1)):
        with pytest.raises(ValueError):
            bankmesh.validate(cfg|change,[section])
    for sections in ([],[section|dict(via_refine={})],[section|dict(adaptive_sweep={})]):
        with pytest.raises(ValueError):
            bankmesh.validate(cfg,sections)


def test_bank_mesh_workflow(tmp_path,monkeypatch):
    spec=example()
    spec["sections"]=[{"type":"cutout","name":"test"}]
    def section(item,f,z,out):
        n=item.get("via_refine",{}).get("passes",0)
        s=channel()
        s[:,0,0]=.06 if n==0 else .001*n
        (out/"field.vtu").write_text(str(n))
        info=dict(mesh=dict(free_edges=100+n,tetrahedra=200+n),via_geometry=[{}])
        return f,s,dict(name="test",type="cutout",details=info,**osfp.diagnostics(s))
    monkeypatch.setattr(osfp,"_section",section)
    result=osfp.solve(spec,tmp_path)
    assert result["via_mesh_check"]["windows"]==1
    assert result["sections"][0]["details"]["via_convergence"]["selected"]["passes"]==3
    assert (tmp_path/"field.vtu").read_text()=="3"
    assert "Acceptance checks" in (tmp_path/"report.html").read_text(encoding="utf8")
    spec["via_convergence"]["max_passes"]=2
    with pytest.raises(ValueError,match="pass 1 reflection"):
        osfp.solve(spec,tmp_path/"bad")
    assert not (tmp_path/"bad"/"channel.s32p").exists()
    assert not (tmp_path/"bad"/"field.vtu").exists()


def test_cascade_rechecks_previous_windows(monkeypatch,tmp_path):
    spec=example()
    spec["sections"]=[dict(type="cutout")]*2
    def window(item,f,z,out,cfg,labels):
        a=channel()
        b=a.copy()
        b[:,:16,16:]=b[:,16:,:16]=.785*np.eye(16)
        return a,dict(name="test",details={},**osfp.diagnostics(a)),b
    monkeypatch.setattr(bankmesh,"window",window)
    with pytest.raises(ValueError,match="Cascaded bank.*transmission"):
        osfp.solve(spec,tmp_path)
    assert not (tmp_path/"channel.s32p").exists()
