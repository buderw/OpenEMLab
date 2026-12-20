"""Check bounded negative artwork against an independent positive drawing."""
import json
from pathlib import Path

import pytest
from emlab import ipc
from emlab.board import Board


def spec():
    return json.loads(Path("examples/ipc_negative.json").read_text())


def test_negative_plane_matches_positive(tmp_path):
    result=ipc.solve(spec(),tmp_path/"neg")
    positive=ipc.solve(json.loads(Path("examples/ipc.json").read_text()),tmp_path/"pos")
    assert result["negative_planes"]==[dict(source="BOTTOM",layer="B.Cu",net="GND",
        contours=2,flashes=0,strokes=0,profile_mm2=300.,excluded_mm2=41.,before_drilling_mm2=259.)]
    assert result["copper"]==positive["copper"]
    assert not result["split_nets"]
    def ground(name):
        board=Board(dict(board=tmp_path/name/"imported.kicad_pcb")).build({"GND"})
        return board.copper["GND","B.Cu"]
    assert ground("neg").equals(ground("pos"))


@pytest.mark.parametrize("mapping",[
    {},None,{"BOTTOM":""},{"BOTTOM":"VDD"},{"TOP":"GND"},{"MISSING":"VSS"}
])
def test_explicit_layer_binding(mapping):
    with pytest.raises(ValueError,match="negative_planes|unambiguous"):
        ipc.solve(dict(spec(),negative_planes=mapping))


def modified(tmp_path,change):
    s=spec()
    path=tmp_path/"negative.xml"
    xml=Path(s["file"]).read_text()
    changed=change(xml)
    assert changed!=xml
    path.write_text(changed)
    return dict(s,file=str(path))


def test_union_before_inversion(tmp_path):
    def repeat(xml):
        exclusion=xml[xml.index("<Set>"):xml.rindex("</Set>")+6]
        return xml.replace(exclusion,exclusion+exclusion)
    result=ipc.solve(modified(tmp_path,repeat))
    assert result["negative_planes"][0]["contours"]==3
    assert result["negative_planes"][0]["excluded_mm2"]==41


@pytest.mark.parametrize("before,after,error",[
    ('<Set>', '<Set polarity="NEGATIVE">', "positive polarity"),
    ('<Set>', '<Set><Pad/>', "Unsupported Pad"),
    ('<Set>', '<Set><Features><Line/></Features>', "line description"),

    ('<PolyBegin x="13"', '<PolyBegin x="31"', "closed ring")
])
def test_unsupported_negative_artwork(tmp_path,before,after,error):
    s=modified(tmp_path,lambda xml:xml.replace(before,after,1))
    with pytest.raises(ValueError,match=error):
        ipc.solve(s,tmp_path)
    assert not (tmp_path/"imported.kicad_pcb").exists()


def test_missing_or_unbounded_mask(tmp_path):
    def remove(xml):
        return xml[:xml.index('<LayerFeature layerRef="BOTTOM">')]+xml[xml.index('</Step>'):]
    with pytest.raises(ValueError,match="explicit exclusion"):
        ipc.solve(modified(tmp_path,remove))
    with pytest.raises(ValueError,match="outside board"):
        ipc.solve(modified(tmp_path,lambda xml:xml.replace('x="15"','x="31"')))
    def fill(xml):
        return xml[:xml.index('<Cutout>')]+xml[xml.index('</Cutout>')+9:]
    with pytest.raises(ValueError,match="No valid copper"):
        ipc.solve(modified(tmp_path,fill))


def test_negative_flashes_and_strokes(tmp_path):
    s=json.loads(Path("examples/ipc_clearances.json").read_text())
    r=ipc.solve(s,tmp_path)
    plane=r["negative_planes"][0]
    assert (plane["flashes"],plane["strokes"],plane["contours"])==(3,1,2)
    copper=next(row for row in r["copper"] if row["net"]=="GND")
    assert copper["islands"]==1 and copper["voids"]==3
    assert copper["area_mm2"]==pytest.approx(255.15,abs=.002)
    board=Board(dict(board=tmp_path/"imported.kicad_pcb")).build({"GND"})
    ground=board.copper["GND","B.Cu"]
    from shapely import Point
    for x,y in [(7,7.39),(12,7.39),(9,7),(21.7,7)]:
        assert not ground.covers(Point(x,y))
    assert ground.covers(Point(21,7.7))
    assert ground.covers(Point(9,7.12))


@pytest.mark.parametrize("flash,err",[
    ('<Circle diameter="1"/>',"explicit flash"),
    ('<Location x="0" y="0"/><Circle diameter="1"/>',"outside board"),
    ('<Xform mirror="true"/><Location x="7" y="-7"/><RectCenter width="1" height="1"/>',"rotation"),
])
def test_flash_validation(tmp_path,flash,err):
    s=modified(tmp_path,lambda xml:xml.replace("<Set>",f"<Set><Features>{flash}</Features>",1))
    with pytest.raises(ValueError,match=err):
        ipc.solve(s)


def test_negative_arc_does_not_add_copper(tmp_path):
    from math import pi
    arc=('<Set><Features><Arc startX="8" startY="-6" endX="10" endY="-6" '
         'centerX="9" centerY="-6" clockwise="true"><LineDescRef id="trace"/></Arc></Features></Set>')
    s=modified(tmp_path,lambda xml:xml.replace("<Set>",arc+"<Set>",1))
    r=ipc.solve(s,tmp_path)
    plane=r["negative_planes"][0]
    assert plane["strokes"]==1
    assert plane["excluded_mm2"]==pytest.approx(41+pi*(.22+.11**2),abs=.002)
    assert "(arc " not in (tmp_path/"imported.kicad_pcb").read_text()


def test_repeated_positive_flash_is_copper_only(tmp_path):
    extra=('<Set net="TEST"><Features><Location x="4" y="-2"/>'
           '<Location x="6" y="-2"/><RectCenter width="1" height="2"/></Features></Set>')
    s=modified(tmp_path,lambda xml:xml.replace("</LayerFeature>",extra+"</LayerFeature>",1))
    r=ipc.solve(s,tmp_path)
    test=next(row for row in r["copper"] if row["net"]=="TEST")
    assert test["area_mm2"]==pytest.approx(4.)
    assert test["islands"]==2
    assert not r["pins"]
