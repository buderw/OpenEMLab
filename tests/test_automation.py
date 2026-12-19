"""Verify the optimizer never promotes an uncomputed design, and check all exports."""
from copy import deepcopy
import json
from pathlib import Path
import sqlite3
from xml.etree import ElementTree
from zipfile import ZipFile
import numpy as np
import pytest

from emlab import optimize, review, escalate, experiment
from emlab.__main__ import run,arguments


def example(name):
    return json.loads(Path(f"examples/{name}.json").read_text())


def test_search_constraints_and_replay(tmp_path):
    spec=example("optimize")
    original=deepcopy(spec)
    r=optimize.solve(spec,tmp_path)
    assert spec==original
    assert r["candidates"]==81 and r["evaluations"]==12
    assert 0<r["feasible"]<12
    assert len({tuple(row["parameters"].values()) for row in r["history"]})==12
    assert r["best"] in r["history"]
    assert r["best"]["passed"] and r["best"]["metrics"][spec["minimize"]]==min(
        row["metrics"][spec["minimize"]] for row in r["history"] if row["passed"])
    assert len((tmp_path/"solver.jsonl").read_text().splitlines())==24
    selected=json.loads((tmp_path/"selected.json").read_text())
    for name,study in selected.items():
        assert study["width_mm"]==r["best"]["parameters"]["width_mm"]
        measured=experiment.evaluate("pair",study,6400,tmp_path)
        assert measured["impedance_diff_ohm"]==pytest.approx(r["best"]["metrics"][name+".impedance_diff_ohm"])
    assert r["history"][5]["forecast"]["sigma"][0]>0


def test_joint_physics_and_infeasible(tmp_path):
    spec=example("boardsearch")
    r=optimize.solve(spec,tmp_path)
    assert r["best"] and r["best"]["metrics"]["Modes.first_mode_Hz"]>=380
    selected=json.loads((tmp_path/"selected.json").read_text())
    assert selected["Modes"]["thickness_mm"]==selected["Bow"]["airflow"]["thickness_mm"]
    spec["metrics"]["Modes.first_mode_Hz"]["min"]=1e10
    spec["budget"]=3
    spec["initial"]=2
    r=optimize.solve(spec,tmp_path)
    assert not r["best"] and json.loads((tmp_path/"selected.json").read_text())=={}
    spec["variables"]["pressure_Pa"]["paths"].append("Modes.thickness_mm")
    with pytest.raises(ValueError,match="multiple"):
        optimize.solve(spec)


def test_predict_seen_and_unseen():
    x=np.array([[0.],[1.]])
    y=np.array([[2.,3.],[4.,3.]])
    mean,std=optimize.predict(x,y,np.array([[0.],[.5],[1.]]),.5)
    np.testing.assert_allclose(mean,[[2,3],[3,3],[4,3]])
    assert std[1,0]>std[0,0]*100 and np.isfinite(std).all()


def test_report_exports(tmp_path):
    spec=dict(title="Design & test",metrics={"loss_dB":{"max_change":.5}},tables=["measurements","changes"],runs=[])
    for name,v in [("A",2.),("B",2.75)]:
        p=tmp_path/(name+".json")
        p.write_text(json.dumps(dict(loss_dB=v,warnings=["Review <source>"])))
        spec["runs"].append(dict(name=name,file=str(p)))
    result=review.solve(spec,tmp_path)
    assert result["failed"]==1
    with ZipFile(tmp_path/"review.docx") as z:
        xml=ElementTree.fromstring(z.read("word/document.xml"))
        assert len(xml.findall(".//{*}tbl"))==2
        assert "+0.75" in "".join(xml.itertext()) and "Review <source>" not in "".join(xml.itertext())
    db=sqlite3.connect(tmp_path/"review.sqlite")
    try:
        assert db.execute("SELECT run,delta FROM violations").fetchall()==[("B",.75)]
        assert db.execute("SELECT count(*) FROM warnings").fetchone()[0]==2
    finally:
        db.close()
    spec["metrics"]={"absent":{}}
    with pytest.raises(ValueError,match="Unknown"):
        review.solve(spec)


def test_escalation_and_skip(tmp_path):
    spec=example("escalate")
    r=escalate.solve(spec,tmp_path)
    assert r["layout_violations"]>0
    assert r["channels"]["Link"]["sweep_Hz"][2]==4e9
    channel=deepcopy(spec["channels"][0])
    channel["protocol"]["profile"]={"preset":"pcie6"}
    study,rate=escalate.extraction(channel,spec["board"])
    assert rate==32000 and study["window"]["mesh_mm"]<.34
    assert r["channels"]["Link"]["finding_indices"]
    assert any(x["method"]=="Maxwell" for x in r["channels"]["Link"]["route_plan"]["sections"])
    spec["rules"]=[dict(kind="width",name="Nominal",group="link",min_mm=.001)]
    spec["channels"][0]["on_rules"]=["Nominal"]
    r=escalate.solve(spec,tmp_path)
    assert r["skipped"]==1 and r["channels"]["Link"]["status"]=="skipped"
    spec["channels"][0]["on_rules"]=["typo"]
    with pytest.raises(ValueError,match="Unknown"):
        escalate.solve(spec)


def test_log_filter_and_failure(tmp_path):
    run(arguments(["weave","examples/weave.json","-o",str(tmp_path),"--log-level","warning","--log-contains","PERIODIC"]))
    rows=[json.loads(line) for line in (tmp_path/"events.jsonl").read_text().splitlines()]
    assert len(rows)==1 and rows[0]["level"]=="warning"
    p=tmp_path/"broken.json"
    p.write_text("{}")
    with pytest.raises(KeyError):
        run(arguments(["weave",str(p),"-o",str(tmp_path)]))
    rows=[json.loads(line) for line in (tmp_path/"events.jsonl").read_text().splitlines()]
    assert rows[-1]["level"]=="error" and rows[-1]["elapsed_s"]>=rows[0]["elapsed_s"]


def test_two_marker_report(tmp_path):
    from emlab import scope
    scope.solve(example("scope"),tmp_path)
    html=(tmp_path/"report.html").read_text()
    assert "Sample RMS" in html and "Peak to peak" in html
    assert "Clear markers" in html
