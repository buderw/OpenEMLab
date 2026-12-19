import json
from pathlib import Path
import pytest
from emlab import pads
from emlab.board import Board,_items,_xy


def example():
    return json.loads(Path("examples/pads.json").read_text())


def test_routes(tmp_path):
    r=pads.solve(example(),tmp_path)
    assert r["length_mm"]=={"D_P":18,"D_N":18}
    b=Board(dict(board=tmp_path/"imported.kicad_pcb"))
    tracks=list(_items(b.root,"segment"))
    assert len(tracks)==2
    assert _xy(tracks[1],"start")==pytest.approx([1,5.35])
    assert r["gaps"][0]["gap_mm"]==pytest.approx(.2)


@pytest.mark.parametrize("replacement",["19 5 0 0.15 0","19 5 2 0.15 0","19 5 65 0.15 0 VIA",""])
def test_bad_route(tmp_path,replacement):
    path=tmp_path/"bad.asc"
    path.write_text(Path("examples/pads.asc").read_text().replace("19 5 65 0.15 0",replacement))
    with pytest.raises(ValueError):
        pads.solve(dict(example(),file=str(path)))
