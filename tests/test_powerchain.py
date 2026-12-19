import json
import math
from pathlib import Path
import pytest
from emlab import powerchain, rails


@pytest.fixture
def spec():
    return json.loads(Path("examples/powerchain.json").read_text())


def test_tree(spec, tmp_path):
    r = powerchain.solve(spec, tmp_path)
    assert r["violations"] == 0 and abs(r["power_residual_W"]) < 1e-9
    # High voltage root of (3.3 - Vin) Vin / R = Pout / efficiency.
    core = r["stages"]["Core"]
    assert core["input_V"] == pytest.approx((3.3 + math.sqrt(3.3**2 - 4*.05*3/.85))/2)
    assert core["input_A"] == pytest.approx(3/.85/core["input_V"])
    assert r["stages"]["Quiet"]["input_A"] == pytest.approx(.51)
    assert r["package_loss_W"]["U1"] == pytest.approx(
        r["input_W"]*.1 + .51*(3.3-.51*.01) - .9)
    assert r["device_W"] == pytest.approx(2*3.3 + .5*1.79 + 3*.97)
    replay = rails.solve(json.loads((tmp_path/"rails.json").read_text()))
    assert replay["total_loss_W"] == pytest.approx(r["distribution_loss_W"])
    phases = replay["rails"]["Bus"]["regulators"]["Bus"]["phases"]
    assert phases["A"]["current_A"] == pytest.approx(2*phases["B"]["current_A"])
    assert phases["B"]["current_A"] == pytest.approx((2+.51+core["input_A"])/3)
    assert (tmp_path/"report.html").is_file()


def test_reverse_order_and_limits(spec):
    spec["packages"].reverse()
    spec["packages"][0]["stages"][0]["loads"][0]["current_A"] = 6
    result = powerchain.solve(spec)
    assert result["rails"]["Core"]["violations"] == 2


@pytest.mark.parametrize("before,after,match", [
    ("Bus,B,3.3", "Bus,B,3.4", "conflicts"),
    ("Bus,B", "Bus,A", "Duplicate"),
    ("Core,OUT", "Typo,OUT", "unknown stage"),
])
def test_phase_validation(spec, tmp_path, before, after, match):
    p = tmp_path/"in.csv"
    p.write_text(Path(spec["file"]).read_text().replace(before, after))
    spec["file"] = str(p)
    with pytest.raises(ValueError, match=match):
        powerchain.solve(spec)


def test_bad_map(spec):
    del spec["layout"]["Bus"]["pins"]["Quiet"]
    with pytest.raises(ValueError, match="input pins"):
        powerchain.solve(spec)


def test_cycle(spec):
    spec["packages"][0]["stages"][0]["from"] = "Core"
    with pytest.raises(ValueError, match="Cycle"):
        powerchain.solve(spec)


def test_dropout(spec):
    spec["packages"][0]["stages"][1]["dropout_V"] = 1.5
    with pytest.raises(ValueError, match="headroom"):
        powerchain.solve(spec)


def test_collapse(spec):
    spec["layout"]["Bus"]["branches"][-1]["r_ohm"] = 2
    with pytest.raises(ValueError, match="Nonpositive|converge"):
        powerchain.solve(spec)
