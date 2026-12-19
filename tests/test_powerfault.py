import json
from pathlib import Path
import pytest
from emlab.powerfault import solve


def example():
    return json.loads(Path("examples/powerfault.json").read_text())


def test_impacts(tmp_path):
    spec=example()
    r=solve(spec,tmp_path)
    assert spec==example()
    assert r["loss_change_W"]==pytest.approx(-.005*3**2)
    assert r["affected"]==5 and r["unresolved"]==2
    assert (tmp_path/"effects.csv").is_file()
    damaged=next(a for a in r["loads"] if a["case"]=="Damaged trace" and a["load"]=="CPU")
    assert damaged["voltage_V"]==pytest.approx(.91)
    assert damaged["state"]=="outside_limits"
    assert all(a["state"]=="unpowered" for a in r["loads"] if a["case"]=="Bus off")


def test_conflict():
    spec=example()
    spec["changes"][0]["before"]=0
    with pytest.raises(ValueError,match="Stale"):
        solve(spec)


def test_unresolved():
    spec=example()
    spec["faults"][0]["after"]=10
    r=solve(spec)
    assert r["unresolved"]==5
    assert r["cases"][2]["loss_W"] is None
