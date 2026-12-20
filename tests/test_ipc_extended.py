"""Retained via lands, selective clearances and connectivity round trips."""
from pathlib import Path
import json
import math

import pytest
import shapely as sh

from emlab import board,ipc


def sample():
    return json.loads(Path("examples/ipc_extended.json").read_text())


def test_selective_clearance(tmp_path):
    r=ipc.solve(sample(),tmp_path)
    assert not r["split_nets"] and not r["unresolved"]
    rows={(v["net"],v["layer"]):v for v in r["copper"]}
    for key,opening in [(("GND","In1.Cu"),1.5*1.2),(("VDD","In2.Cu"),math.pi*.65**2)]:
        row=rows[key]
        assert (row["islands"],row["voids"])==(1,3)
        # Each connected pour has one clearance, one own bore, one mounting hole.
        area=opening+math.pi*(.2**2+.5**2)
        assert row["enclosed_void_mm2"]==pytest.approx(area,abs=.002)
        assert row["area_mm2"]==pytest.approx(28*8-area,abs=.002)
    land=rows["VDD","In1.Cu"]
    assert (land["islands"],land["voids"])==(1,1)
    assert land["area_mm2"]==pytest.approx(math.pi*(.4**2-.2**2),abs=.001)
    assert ("GND","In2.Cu") not in rows
    dc=json.loads(Path("examples/ipc_vias_dc.json").read_text())
    dc["board"]=str(tmp_path/"imported.kicad_pcb")
    pcb=board.Board(dc).build({"GND","VDD"})
    assert pcb.copper["GND","In1.Cu"].covers(sh.Point(15.6,7))
    assert not pcb.copper["GND","In1.Cu"].covers(sh.Point(15.6,3))
    assert pcb.copper["VDD","In1.Cu"].covers(sh.Point(15.3,3))
    assert sorted(len(v.land_layers) for v in pcb.barrels)==[3,4]
    assert board.solve(dc)["loads"]["U1"]["load_V"]>0


@pytest.mark.parametrize("old,new,match",[
    ('width="1.5" height="1.2"','width="1.5" height="0.8"',"larger"),
    ('padUse="ANTIPAD"><Location x="0"', 'padUse="ANTIPAD"><Location x="0.1"',"centered"),
    ('layerRef="P1" padUse="ANTIPAD"', 'layerRef="P1" padUse="REGULAR"',"Duplicate"),
    ('layerRef="P1" padUse="ANTIPAD"', 'layerRef="TOP" padUse="ANTIPAD"',"internal"),
    ('layerRef="P1" padUse="ANTIPAD"', 'layerRef="P1" padUse="THERMAL"',"regular padstack"),
    ('<LayerFeature layerRef="P1">','<LayerFeature layerRef="P1"><Set net="GND"><Features>'
     '<Line startX="14" startY="-3" endX="14.2" endY="-3"><LineDescRef id="trace"/></Line>'
     '</Features></Set>',"intersects"),
    ('<Set net="VDD" padUsage="VIA">\n            <Pad padstackDefRef="supplyVia"><Location x="15" y="-3"/><Circle diameter="0.8"/></Pad>\n          </Set>',"","Missing Pad"),
])
def test_ambiguous_clearance_fails(tmp_path,old,new,match):
    spec=sample()
    xml=Path(spec["file"]).read_text()
    assert old in xml
    modified=tmp_path/"changed.xml"
    modified.write_text(xml.replace(old,new,1))
    with pytest.raises(ValueError,match=match):
        ipc.solve(dict(spec,file=str(modified)))
