"""Topology, physics controls and stop conditions for local via refinement."""
import json
from pathlib import Path

import numpy as np
import pytest
import shapely as sh

from emlab import autopair, cutout, hybrid


def sample():
    return json.loads(Path("examples/autopair_local.json").read_text())


def window():
    s=sample()
    del s["via_convergence"],s["frequency_hz"],s["line_audit_mm"]
    return hybrid.expand(s,single=True)[1]


def test_refinement_is_conforming_and_preserves_ports():
    cfg=window()
    *_,base,original=cutout._geometry(cfg)
    local=dict(margin_mm=.16,passes=3,target_mm=.105)
    *_,xy,tri=cutout._geometry(dict(cfg,via_refine=local))
    assert len(tri)>len(original)
    assert set(map(tuple,base))<=set(map(tuple,xy))
    assert (np.diff(tri,axis=1)>0).all()
    for x in (base[:,0].min(),base[:,0].max()):
        np.testing.assert_array_equal(base[base[:,0]==x],xy[xy[:,0]==x])
    edges,count=np.unique(tri[:,[[0,1],[0,2],[1,2]]].reshape(-1,2),axis=0,return_counts=True)
    assert count.max()==2
    outer=sh.box(*base.min(axis=0),*base.max(axis=0))
    assert sh.covers(outer.boundary,sh.linestrings(xy[edges[count==1]])).all()
    polygons=sh.polygons(xy[tri])
    assert (sh.area(polygons)>0).all()
    assert sh.area(polygons).sum()==pytest.approx(outer.area)
    assert sh.union_all(polygons).symmetric_difference(outer).area<1e-8


@pytest.mark.parametrize("option",[
    dict(margin_mm=1,passes=1),dict(margin_mm=.16,passes=True),
    dict(margin_mm=.16,passes=2,target_mm=-1),dict(margin_mm=.16,passes=6),
    dict(margin_mm=.16,passes=1,unknown=True)])
def test_bad_via_settings(option):
    with pytest.raises(ValueError):
        cutout._geometry(dict(window(),via_refine=option))


def test_real_window_selection():
    s=sample()
    s["frequency_hz"]=s["frequency_hz"][:3]
    s["via_convergence"]["required_changes"]=2
    s["line_audit_mm"]=.6
    original=json.dumps(s)
    r=autopair.solve(s)
    assert json.dumps(s)==original
    plan=r["route_plan"]["sections"]
    assert [p["method"] for p in plan]==["quasi-TEM","Maxwell","quasi-TEM"]
    for lead in (plan[0],plan[-1]):
        control=lead["line_audit"]
        x0,y0,x1,y1=control["bounds_mm"]
        assert x1-x0==pytest.approx(min(.6,lead["length_mm"]),abs=1e-6)
        assert x0+x1==pytest.approx(lead["bounds_mm"][0]+lead["bounds_mm"][2])
        for key in ("reflection","transmission","conversion"):
            assert max(control[key])==pytest.approx(control["errors"][key])
    audit=plan[1]["via_convergence"]
    assert audit["selected"]==r["section_inputs"][1]["via_refine"]
    assert audit["selected"]["passes"]==2
    assert np.all(np.diff([row["free_edges"] for row in audit["history"]])>0)
    for row in audit["history"][1:]:
        assert all(row["change"][k]<=limit for k,limit in audit["limits"].items())


def test_refuse_false_convergence(monkeypatch):
    s=sample()
    cfg=window()
    f=s["frequency_hz"]
    def fake(spec):
        n=spec.get("via_refine",{}).get("passes",0)
        net=np.zeros((len(f),4,4))
        net[:,0,0]=.1*(n%2)
        net[:,:2,2:]=net[:,2:,:2]=.7*np.eye(2)
        return dict(frequency_hz=f,s_real=net,s_imag=net*0,via_geometry=[{}],
                    mesh=dict(free_edges=n+1,tetrahedra=10))
    monkeypatch.setattr(cutout,"solve",fake)
    with pytest.raises(ValueError,match="Via refinement failed.*pass 4 reflection"):
        autopair._window(cfg,s["via_convergence"])
    with pytest.raises(ValueError,match="direct samples"):
        autopair._policy(s,f[:2])
    with pytest.raises(ValueError,match="required_changes"):
        autopair._policy(dict(s,via_convergence=dict(s["via_convergence"],required_changes=1)),f)
