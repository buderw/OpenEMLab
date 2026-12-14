import csv
import json
from pathlib import Path
import pytest

from emlab.schematic import solve


def sample(fixed=True):
    s=json.loads(Path("examples/schematic.json").read_text())
    if fixed:
        s["links"][0][1],s["links"][1][1]="card.J2.1","card.J2.2"
        s["boards"]["card"]["C1"]["derating"]=.8
    return s


def codes(s):
    return sorted(r["code"] for r in solve(s)["findings"])


def test_pair_and_limits(tmp_path):
    s=sample(False)
    r=solve(s,tmp_path)
    assert r["finding_count"]==3 and codes(s)==["derating","mapping","mapping"]
    assert r["board_count"]==2 and r["component_count"]==8
    with (tmp_path/"findings.csv").open(encoding="utf8") as stream:
        rows=list(csv.DictReader(stream))
    assert len(rows)==3 and "1.625 V" in rows[0]["detail_json"]
    assert 'href="#g' in (tmp_path/"report.html").read_text(encoding="utf8")
    assert codes(sample())==[]


def test_switch_and_capacitor():
    s=sample()
    model=s["library"]["DEMO-R"]
    model["series"]="switch"
    for ref in ("R1","R2"):
        s["boards"]["cpu"][ref]["closed"]=True
    assert not codes(s)
    s["boards"]["cpu"]["R1"]["closed"]=False
    assert codes(s)==["mapping","no_driver","no_receiver"]
    model["series"]="capacitor"
    s["buses"][0]["path"]="extended"
    assert codes(s)==["no_driver","no_driver","no_receiver","no_receiver"]
    r=solve(s)
    assert any({"cpu.U1.P","card.U2.P"}<=set(g) for g in r["extended_paths"].values())
    assert not any({"cpu.U1.P","card.U2.P"}<=set(g) for g in r["dc_paths"].values())


def test_symbol_and_power():
    s=sample()
    card=s["boards"]["card"]
    card["U2"]["symbol"]["N"]="out"
    card["C1"]["nets"]["2"]="P"
    s["library"]["DEMO-SUPPLY"]["pins"]["V"]["voltage_V"]=3.3
    assert codes(s)==["rail_range","rail_range","required_part","symbol"]
    card["U2"]["nets"]["P"]=None
    assert {"unwired","mapping","no_receiver"}<=set(codes(s))


def test_driver_and_thresholds():
    s=sample()
    s["library"]["DEMO-RX"]["pins"]["P"].update(vil_max=.2,vih_min=1.7,min_V=.1,max_V=1.75)
    assert codes(s)==["high_margin","low_margin","overvoltage","undervoltage"]
    s["boards"]["cpu"]["U1"]["nets"]["N"]="P"
    assert {"contention","bus_short","mapping","no_driver"}<=set(codes(s))


def test_mating():
    s=sample()
    s["links"].pop(2)
    assert {"unmated","supply_missing"}<=set(codes(s))
    s["links"].append(s["links"][0])
    with pytest.raises(ValueError,match="Mate"):
        solve(s)


def test_malformed():
    s=sample()
    s["boards"]["card"]["C1"]["derating"]=0
    with pytest.raises(ValueError,match="Derating"):
        solve(s)
    s=sample()
    s["library"]["DEMO-TX"]["pins"]["N"]["voh_min"]=float("nan")
    with pytest.raises(ValueError,match="finite"):
        solve(s)
    s=sample()
    s["buses"][0]["receivers"]=["card.U2.N"]
    with pytest.raises(ValueError,match="Bus"):
        solve(s)
