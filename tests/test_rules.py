import csv
import json
from pathlib import Path
import pytest
from emlab.rules import solve,classify


def sample():
    return json.loads(Path('examples/rules.json').read_text())


def test_example(tmp_path):
    result=solve(sample(),tmp_path)
    assert result["violation_count"]==10
    with (tmp_path/"violations.csv").open() as fp:
        assert len(list(csv.DictReader(fp)))==10
    rows=result["violations"]
    assert rows[0]["actual"]==pytest.approx(.32)
    assert rows[0]["miss"]==pytest.approx(.03)
    assert rows[0]["x_mm"]==pytest.approx(4)
    runs=[r for r in rows if r["metric"]=="parallel_mm"]
    assert len(runs)==1 and runs[0]["actual"]==pytest.approx(3)
    missing=[r for r in rows if r["metric"]=="uncovered_mm2"]
    assert len(missing)==4 and all(3.6<r["x_mm"]<4.4 for r in missing)
    html=(tmp_path/"report.html").read_text(encoding="utf8")
    assert html.count("<circle ")==10 and "data-net=" in html


@pytest.mark.parametrize("name,role",[
    ("DDR5_A_DQ10","DQ"),("/DDR5/DQS0_P","DQS"),("DDR.CK_T","CK"),("ddr_ca3","CA"),
    ("X_DQSB","other"),("GND","GND"),("dqs-","DQS"),("CLKAUX","other")])
def test_classify(name,role):
    assert classify(name)==role


def test_escapes_and_width(tmp_path):
    spec=dict(board="examples/board_lane.kicad_pcb",
              rules=[dict(name="</script>",kind="width",group="DQ",min_mm=.25)])
    result=solve(spec,tmp_path)
    assert result["groups"]["DQ7"]=="DQ"
    assert result["violation_count"]==15
    assert (tmp_path/"report.html").read_text(encoding="utf8").count("</script>")==1


def test_neckdown_and_custom():
    def drill(board,groups,emit):
        for via in board.barrels:
            if groups[via.net]=="feed" and via.drill<.45:
                emit("small drill",via.net,via.layers[0],via.center,"diameter_mm",via.drill,.45)
    spec=dict(board="examples/board_vias.kicad_pcb",groups={"feed":["VDD"]},
              rules=[dict(name="resistance",kind="neckdown",min_mm=1.,max_mohm=1.)])
    rows=solve(spec,checks=[drill])["violations"]
    assert len(rows)==3
    assert rows[0]["actual"]==pytest.approx(1.724e-8*1e6*2/(.8*.035))
    assert rows[1]["miss"]==pytest.approx(.05)


def test_stitch(tmp_path):
    board=Path("examples/board_vias.kicad_pcb").read_text()
    path=tmp_path/"return.kicad_pcb"
    rule=dict(name="via",kind="stitch",planes=["F.Cu","B.Cu"],return_net="GND",
              net="VDD",max_mm=5)
    spec=dict(board=str(path),rules=[rule])
    path.write_text(board.rstrip()[:-1]+
        '(via (at 25 14) (size 1.2) (drill 0.4) (layers "F.Cu" "B.Cu") (net 2)))')
    rows=solve(spec)["violations"]
    assert len(rows)==1 and rows[0]["x_mm"]==95
    assert rows[0]["actual"]==pytest.approx((70**2+4**2)**.5)
    path.write_text(board.rstrip()[:-1]+
        '(segment (start 10 14) (end 111 14) (width 2) (layer "B.Cu") (net 2)))')
    assert all(r["actual"] is None for r in solve(spec)["violations"])


def test_invalid():
    for override in [dict(group="missing"),dict(unknown="bad"),dict(min_mm=0)]:
        spec=sample()
        spec["rules"][0].update(override)
        with pytest.raises(ValueError):
            solve(spec)
    with pytest.raises(ValueError,match="Ambiguous"):
        classify("DP+",{"net":["DP*"],"dup":["*"]})
