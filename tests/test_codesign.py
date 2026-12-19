from pathlib import Path
import json
import pytest
from emlab import codesign,circuit,board


def example():
    return json.loads(Path("examples/codesign.json").read_text())


def test_replay(tmp_path):
    r=codesign.solve(example(),tmp_path)
    a,b,c=r["history"]
    assert c["loop_ohm"]==pytest.approx(b["loop_ohm"]/2)
    assert a["load_V"]<b["load_V"]<c["load_V"]
    assert c["loss_W"]==pytest.approx((c["load_V"]/.5)**2*c["loop_ohm"])
    model=board.Board(dict(board=tmp_path/"design.kicad_pcb"))
    assert model.pad_net("R1.1")==model.pad_net("V1.1")=="VDD"
    replay=circuit.solve(dict(file=str(tmp_path/"circuit.cir"),probe=["out","0"]))
    assert replay["dc_output_V"]==pytest.approx(r["load_V"])


def test_undo():
    spec=example()
    spec.pop("changes")
    design=codesign.Design(spec)
    original=design.export()
    with pytest.raises(ValueError):
        design.change(length_mm=-2)
    assert design.export()==original
    assert design.change(length_mm=40)["loss_W"]>original["loss_W"]
    design.undo()
    assert design.export()==original


def test_inconsistent_nets():
    spec=example()
    spec["load"]["nets"].reverse()
    with pytest.raises(ValueError):
        codesign.solve(spec)
