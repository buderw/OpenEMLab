import json
from pathlib import Path
import pytest
from emlab import circuit,defgrid


def example():
    return json.loads(Path("examples/defgrid.json").read_text())


def test_cross(tmp_path):
    result=defgrid.solve(example(),tmp_path)
    assert result["drops_V"]==pytest.approx([.15*.125+.1*.125,.15*.125+.05*.2])
    assert result["loss_W"]==pytest.approx(.15**2*.125+.1**2*.125+.05**2*.2)
    replay=circuit.solve(dict(file=tmp_path/"model.cir",probe=["n4","0"]))
    assert replay["dc_output_V"]==pytest.approx(1.2-result["peak_drop_V"])


def test_tap():
    r=defgrid.solve(dict(example(),loads=[dict(at_um=[25,0],current_A=.1)]))
    assert r["peak_drop_V"]==pytest.approx(.1*.01*25/4)


@pytest.mark.parametrize("change",[dict(layer="M6"),dict(net="GND"),dict(source_um=[25,1])])
def test_invalid(change):
    with pytest.raises(ValueError):
        defgrid.solve(dict(example(),**change))


def test_reject_via(tmp_path):
    p=tmp_path/"via.def"
    p.write_text(Path("examples/defgrid.def").read_text().replace("NEW","VIA5 NEW"))
    with pytest.raises(ValueError):
        defgrid.solve(dict(example(),file=str(p)))
