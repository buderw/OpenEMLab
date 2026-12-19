import json
from pathlib import Path
import pytest
from emlab import pdnedit, board


def example():
    return json.loads(Path("examples/pdnedit.json").read_text())


def test_review_and_replay(tmp_path):
    spec=example()
    original=Path(spec["board"]).read_bytes()
    result=pdnedit.solve(spec,tmp_path)
    assert result["before_audit"]["split_nets"]==["VDD"]
    assert result["before_audit"]["isolated"][0]["id"]==4
    assert not result["after_connectivity"]["split_nets"]
    assert result["after_loss_W"]<result["before_loss_W"]
    assert Path(spec["board"]).read_bytes()==original
    replay=board.solve(dict(spec["dc"],board=tmp_path/"edited.kicad_pcb"))
    assert result["after_loss_W"]==pytest.approx(replay["loss_W"])
    assert result["window_count"]>0
    assert all(row["peak_A_mm2"]>=spec["limit_A_mm2"] for row in result["windows"])
    assert (tmp_path/"windows.csv").is_file()


def test_plan_loss_partition():
    s=example()
    plan=pdnedit.Plan(s["board"],s["dc"],window_mm=5,limit_A_mm2=1e-14)
    plan.repair(4).plane("VDD","B.Cu",[21,7,100,13])
    r=plan.run()
    assert sum(w["flagged_W"] for w in r["windows"])==pytest.approx(r["after_loss_W"])


@pytest.mark.parametrize("ids",[[3],[4,4],[0],[]])
def test_unsafe_removal(ids):
    s=example()
    s["operations"][0]["ids"]=ids
    with pytest.raises(ValueError,match="confirmed isolated"):
        pdnedit.solve(s)


def test_short():
    s=example()
    s["operations"][1].update(layer="F.Cu",bounds_mm=[21,7,100,15])
    with pytest.raises(ValueError,match="Short"):
        pdnedit.solve(s)
