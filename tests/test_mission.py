from pathlib import Path
import csv
import json
import pytest
from emlab import mission


def sample():
    return json.loads(Path("examples/mission.json").read_text())


def test_heating_and_balance(tmp_path):
    spec=sample()
    result=mission.solve(spec,tmp_path)
    assert result["energy_J"]==pytest.approx(11.)
    assert result["max_balance_error_W"]<1e-9
    with (tmp_path/"transient.csv").open() as stream:
        rows=list(csv.DictReader(stream))
    assert len(rows)==88
    assert float(rows[8]["min_load_V"])>float(rows[39]["min_load_V"])
    assert result["violation_steps"]>0
    assert result["min_load_V"]<1.04
    finer=mission.solve(dict(spec,dt_s=.125))
    assert abs(finer["peak_C"]-result["peak_C"])<.5
    assert abs(finer["min_load_V"]-result["min_load_V"])<.0001
    assert spec==sample()


def test_fixed_rail(tmp_path):
    spec=sample()
    spec["rail"]["branches"][0].pop("table_C_ohm")
    spec["rail"]["branches"][0]["r_ohm"]=.05
    assert mission.solve(spec)["min_load_V"]==pytest.approx(1.1-.9*.06)
    with pytest.raises(ValueError,match="Map every"):
        mission.solve(dict(spec,layers={}))
    wrong=tmp_path/"bad.csv"
    wrong.write_text("duration_s,misspelled\n5,1\n")
    with pytest.raises(ValueError,match="load name"):
        mission.solve(dict(spec,profile={"file":str(wrong)}))
