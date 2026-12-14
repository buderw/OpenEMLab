import json
from pathlib import Path

import pytest

from emlab import allegro, routebank


def example():
    return json.loads(Path("examples/allegro.json").read_text())


def exchange(tmp_path,rows,units="mil"):
    path = tmp_path/"routes.csv"
    path.write_text("\n".join(["OpenEMLab,1,"+units,*rows,"end,"+str(len(rows))]),encoding="utf8")
    return str(path)


def test_synthetic_eight(tmp_path):
    spec = example()
    result = allegro.solve(spec,tmp_path)
    assert result["geometry"] == pytest.approx(dict(width_mm=.16,gap_mm=.18,height_mm=.1,
            thickness_mm=.018,length_mm=45.,pair_gap_mm=.36))
    assert result["nets"]["TX8_N"]["pins"][-1]["pin"]=="J1.16"
    assert "ASSUMED" in (tmp_path/"report.html").read_text()
    assert len((tmp_path/"paths.csv").read_text().splitlines())==17
    model = routebank.extract(dict(board=str(tmp_path/"imported.kicad_pcb"),
                                   nets=spec["nets"],reference_net="GND"))
    assert model["route_metadata"]["ports_xy_mm"][0] == [5,-10]
    assert model["er"]==3.65
    with pytest.raises(ValueError,match="previous"):
        allegro.solve(dict(file=spec["file"]),tmp_path)


def test_inventory(tmp_path):
    rows = ['line,"A,1","ETCH/TOP",8,0,0,3,4','unsupported,"A,1","via"',
            'pin,"A,1","P","1",3,4','unsupported,"<script>","arc"']
    path = exchange(tmp_path,rows,"mils")
    result = allegro.solve(dict(file=path),tmp_path)
    net = result["nets"]["A,1"]
    assert net["straight_length_mm"]==pytest.approx(.127)
    assert net["unsupported"]==["via"]
    assert net["pins"][0]["xy_mm"]==pytest.approx([.0762,-.1016])
    assert "<script>" not in (tmp_path/"report.html").read_text()
    assert not (tmp_path/"imported.kicad_pcb").exists()


@pytest.mark.parametrize("invalid,match",[
    ("unsupported,P,arc","Unsupported routes"),
    ("unsupported,P,via","Unsupported routes"),
    ("pin,P,J1,12,5,0","endpoint"),
    ("line,N,ETCH/BOTTOM,5,100,12,200,12","signal_layer"),
    ("line,P,ETCH/TOP,5,100,0,100,-10","Non-collinear"),
    ("line,P,ETCH/TOP,NaN,100,0,200,0","coordinate"),
    ("line,R,ETCH/TOP,5,0,30,100,30","exactly")
])
def test_no_silent_simplification(tmp_path,invalid,match):
    rows=["line,P,ETCH/TOP,5,0,0,100,0","line,N,ETCH/TOP,5,0,12,100,12",invalid]
    spec=dict(example(),file=exchange(tmp_path,rows),nets=[["P","N"]])
    with pytest.raises(ValueError,match=match):
        allegro.solve(spec,tmp_path)
    assert not (tmp_path/"imported.kicad_pcb").exists()


def test_single_mil_pair(tmp_path):
    rows=["line,P,ETCH/TOP,5,0,0,100,0","line,N,ETCH/TOP,5,0,12,100,12"]
    spec=dict(example(),file=exchange(tmp_path,rows),nets=[["P","N"]])
    assert allegro.solve(spec,tmp_path)["geometry"]["length_mm"]==pytest.approx(2.54)


def test_guards(tmp_path):
    with pytest.raises(ValueError,match="assume_solid_plane"):
        allegro.solve(dict(example(),assume_solid_plane=False),tmp_path)
    with pytest.raises(ValueError,match="native .brd"):
        allegro.solve(dict(file="sample.brd"),tmp_path)
    path = exchange(tmp_path,["unsupported,P,via"],"unspecified")
    with pytest.raises(ValueError,match="units"):
        allegro.solve(dict(file=path),tmp_path)
    Path(path).write_text("OpenEMLab,1,mils\nline,P,ETCH/TOP,5,0,0,100,0\nend,2")
    with pytest.raises(ValueError,match="Incomplete"):
        allegro.solve(dict(file=path),tmp_path)
