"""Independent clock, trim and rank checks for the memory timing workflow."""
from copy import deepcopy
import csv
import json
from pathlib import Path

import numpy as np
import pytest

from emlab import memory,network


def spec():
    s=json.loads(Path("examples/memory.json").read_text())
    for rank in s["ranks"].values():
        lane=rank["lanes"]["Byte0"]
        for path in [rank["clock"],*rank["ca"].values(),lane["strobe"],*lane["data"].values()]:
            del path["file"]
    return s


def test_limited_leveling_and_recovery(tmp_path):
    study=spec()
    before=deepcopy(study)
    r=memory.solve(study,tmp_path)
    assert study==before
    json.dumps(r,allow_nan=False)
    assert r["failed_groups"]==1
    assert r["rank_count"]==2 and r["worst_margin_ps"]==pytest.approx(-15,abs=.01)
    writes=[g for g in r["groups"] if g["direction"]=="write"]
    assert [g["leveling"]["tap"] for g in writes]==[11,24]
    assert writes[1]["timing"]["within_budget"] and not writes[1]["passed"]
    with (tmp_path/"memory.csv").open() as f:
        rows=list(csv.DictReader(f))
    fail=[row for row in rows if row["passed"]=="False"]
    assert len(fail)==1 and fail[0]["rank"]=="R1" and fail[0]["direction"]=="level"
    assert "Memory interface" in (tmp_path/"report.html").read_text(encoding="utf8")
    study["write"]["level"]["axis"]["max_tap"]=32
    assert memory.solve(study)["within_budget"]


def test_ca_rate_and_clock():
    study=spec()
    study["ranks"].pop("R1")
    study["ranks"]["R0"]["ca"]["CA0"]["delay_ps"]+=155
    r=memory.solve(study)
    assert not r["groups"][0]["passed"]
    study["command_cycles"]=2
    slower=memory.solve(study)
    assert slower["groups"][0]["passed"]
    assert r["clock_MHz"]==slower["clock_MHz"]==3200
    assert slower["command_mtps"]==1600
    assert slower["groups"][0]["clock_delay_ps"]==r["groups"][0]["clock_delay_ps"]
    assert slower["groups"][1]["leveling"]==r["groups"][1]["leveling"]


def test_read_direction_and_load(tmp_path):
    study=spec()
    study["ranks"].pop("R1")
    lane=study["ranks"]["R0"]["lanes"]["Byte0"]
    file=tmp_path/"forward.s4p"
    f=np.linspace(0,40e9,81)
    s=np.zeros((len(f),4,4),complex)
    for i in range(2):
        s[:,i+2,i]=.9
        s[:,i,i+2]=.65
        s[:,i,i]=.08
    network.write(file,f,s,50)
    lane["data"]={"DQ":dict(file=str(file),mode="positive")}
    for state in ("read","write"):
        study["terminations"][state]["dq"].update(source_ohm=50,load_ohm=50)
    groups=memory.solve(study)["groups"]
    def height(g):
        return g["timing"]["data"]["DQ"]["eye_height_at_sample"]
    assert height(groups[1])==pytest.approx(1.8,abs=.002)
    assert height(groups[2])==pytest.approx(1.3,abs=.002)
    training=groups[2]["timing"]["training"]
    assert training["final_margin_ps"]>=training["initial_margin_ps"]
    study["terminations"]["read"]["dq"]["load_ohm"]=150
    changed=memory.solve(study)["groups"]
    assert height(groups[1])==height(changed[1])
    assert height(changed[2])==pytest.approx(1.3/(1-.5*.08),abs=.002)


def test_incompatible_inputs():
    study=spec()
    with pytest.raises(ValueError,match="command_cycles"):
        memory.solve(dict(study,command_cycles=3))
    study["ranks"]["R0"]["lanes"]["Byte1"]=study["ranks"]["R0"]["lanes"]["Byte0"]
    with pytest.raises(ValueError,match="repeated"):
        memory.solve(study)
    study=spec()
    study["terminations"]["write"]["dq"]["load_ohm"]=0
    with pytest.raises(ValueError,match="load_ohm"):
        memory.solve(study)
