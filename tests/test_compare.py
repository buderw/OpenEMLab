import json
from pathlib import Path
import numpy as np
import skrf as rf
import pytest
from emlab import compare, deembed, cutout, network


@pytest.mark.parametrize("sides",["left","right","both"])
def test_remove_fixtures(sides):
    rng=np.random.default_rng(215)
    def block():
        s=.04*(rng.normal(size=(6,4,4))+1j*rng.normal(size=(6,4,4)))
        s+=.62*np.eye(4)[[2,3,0,1]]
        return rf.Network(f=np.arange(1,7),f_unit="ghz",s=s,z0=50)
    left,dut,right=block(),block(),block()
    chain=dut
    fixtures={}
    if sides!="right":
        chain=left**chain
        fixtures["left"]=left.s
    if sides!="left":
        chain=chain**right
        fixtures["right"]=right.s
    recovered,gain=deembed.remove(chain.s,**fixtures)
    assert gain>1
    np.testing.assert_allclose(recovered,dut.s,atol=1e-13)
    with pytest.raises(ValueError,match="transmission"):
        deembed.remove(chain.s,left=np.zeros_like(left.s))


def test_compare_polarity_and_grid(tmp_path):
    item=dict(file="examples/multiport.s8p",name="A",order=[1,3,5,7])
    def run(**kwargs):
        return compare.solve(dict(references=[item,dict(item,name="B",**kwargs)]),tmp_path)
    assert run()["outside_targets"]==0
    wrong=run(order=[1,3,7,5])
    assert wrong["outside_targets"]==1
    html=(tmp_path/"report.html").read_text(encoding="utf8")
    assert 'class="Fail"' in html and "phase_deg at" in html and "B vs A" in html
    assert wrong["comparisons"]["B"]["peaks"]["phase_deg"]["value"]==pytest.approx(180)
    f,s,z=network.read(item["file"],item["order"])
    file=tmp_path/"short.s4p"
    network.write(file,f[1:],s[1:],z)
    with pytest.raises(ValueError,match="grids"):
        run(file=str(file),order=None)
    with pytest.raises(ValueError,match="grids"):
        deembed.solve(dict(measured=item,left=dict(file=str(file))))


def test_local_refinement(tmp_path):
    base=json.loads(Path("examples/compare.json").read_text())["cutout"]
    local=dict(bounds_mm=[13,9.9,13.4,10.5],pitch_mm=.15)
    result=compare.solve(dict(cutout=base,variants=[dict(name="Local",refine=[local])]),tmp_path)
    inputs=result["inputs"]
    assert inputs["Local"]["mesh"]["free_edges"]>inputs["Base"]["mesh"]["free_edges"]
    assert (tmp_path/"report.html").is_file()
    assert len((tmp_path/"comparison.csv").read_text().splitlines())==4
    with pytest.raises(ValueError,match="Refinement"):
        cutout.solve(dict(base,refine=[dict(local,pitch_mm=.5)]))


def test_auto_refine_stopping_rule(tmp_path,monkeypatch):
    import copy
    spec=json.loads(Path("examples/compare.json").read_text())["cutout"]
    sample=cutout.solve(spec)
    def refine(settings):
        out=copy.deepcopy(sample)
        out["mesh"]["free_edges"]=round(100/settings["mesh_mm"])
        return out
    monkeypatch.setattr(cutout,"solve",refine)
    result=compare.solve(dict(cutout=spec,auto_refine={"steps":4}),tmp_path)
    assert result["studies"]==3 and result["refinement"]["stable_xy"]
    monkeypatch.setattr(cutout,"solve",lambda settings:sample)
    assert not compare.solve(dict(cutout=spec,auto_refine={}),tmp_path)["refinement"]["stable_xy"]
