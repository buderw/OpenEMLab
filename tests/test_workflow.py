import json
from pathlib import Path
import numpy as np
import pytest
from emlab.workflow import Session,solve,series


def example():
    return json.loads(Path("examples/workflow.json").read_text())


def test_link_and_view(tmp_path):
    spec=example()
    result=solve(spec,tmp_path)
    assert len(result["rows"])==7
    assert (tmp_path/"cases.csv").is_file()
    assert spec==example()
    for row in result["rows"]:
        assert row["rise_K"]==pytest.approx(row["loss_W"]/.08)
        assert row["loss_mW"]==pytest.approx(1000*row["loss_W"])


def test_session(tmp_path):
    spec=example()
    spec["steps"][0]["study"]="fixture"
    path=tmp_path/"session.json"
    with Session() as session:
        session.register("fixture",lambda s:dict(copper_W=s["load_ohm"]))
        result=session.run(spec)
        session.save(path)
    with pytest.raises(RuntimeError):
        session.run(spec)
    with Session.resume(path) as other:
        assert other.history==[result]
        assert other.history[0]["rows"][1]["rise_K"]==pytest.approx(1.5/.08)
        with pytest.raises(ValueError):
            other.run(spec)
        assert len(other.history)==1


def test_filters():
    rows=[dict(x=x) for x in [1,3,9]]
    np.testing.assert_allclose(series(rows,dict(column="x",filters=[dict(moving_mean=2),dict(difference_from=0)])),[0,1,5])
    with pytest.raises(ValueError):
        series(rows,dict(column="x",filters=[dict(moving_mean=4)]))


def test_cycle():
    spec=example()
    spec["steps"].reverse()
    with pytest.raises(ValueError,match="unavailable"):
        solve(spec)
