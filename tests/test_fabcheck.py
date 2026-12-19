import csv
import json
from pathlib import Path

import pytest
import sexpdata

from emlab.fabcheck import solve, width_mm


def example():
    return json.loads(Path("examples/fabcheck.json").read_text())


def test_inverse_and_foil():
    current = .048 * 10**.44 * 100**.725
    assert width_mm(current,10,.0254,False) == pytest.approx(2.54)
    assert width_mm(current/2,10,.0508,True) == pytest.approx(1.27)


def test_export_and_audit(tmp_path):
    result = solve(example(),tmp_path)
    assert result["violations"] == 1
    assert result["failures"][0]["item"] == "segment4"
    rules = (tmp_path/"fabrication.kicad_dru").read_text()
    parsed = sexpdata.loads("("+rules+")")
    assert parsed[0][1] == 1
    assert len(parsed) == 7
    assert "A.NetName == 'VDD' && A.Layer == 'F.Cu'" in rules
    row = result["width_rules"]["VDD"]["F.Cu"]
    assert row["matched"] == 3
    assert row["calculated_mm"] <= row["minimum_mm"] < row["calculated_mm"]+.001
    assert f'{row["minimum_mm"]:.3f}mm' in rules
    with (tmp_path/"findings.csv").open() as f:
        checks = list(csv.DictReader(f))
    assert len(checks) == 13
    assert all(float(c["margin"]) >= 0 for c in checks if c["failed"]=="False")


def test_via_limits():
    result = solve(dict(example(),budgets=[],min_ring_mm=.401,min_drill_mm=.401,max_aspect=3.9))
    assert result["violations"] == 8
    ratios = [r for r in result["failures"] if r["test"]=="max_aspect"]
    assert len(ratios) == 2
    assert ratios[0]["margin"] == pytest.approx(-.1)


@pytest.mark.parametrize("change",[dict(net="*"),dict(net="MISSING"),dict(current_A=40),
                                    dict(rise_C=101),dict(rise_C=0),dict(current_A=True)])
def test_invalid(change):
    spec = example()
    spec["budgets"][0].update(change)
    with pytest.raises(ValueError):
        solve(spec)


def test_floor_and_conflicting_budgets():
    spec = example()
    spec["min_width_mm"] = 1.8001
    result = solve(spec)
    assert result["width_rules"]["GND"]["F.Cu"]["minimum_mm"] == 1.801
    spec["budgets"].append(spec["budgets"][0])
    with pytest.raises(ValueError):
        solve(spec)
