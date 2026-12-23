"""Synthetic fabrication imports and full-wave via checks."""
import json
from pathlib import Path

import numpy as np
import pytest
import skrf

from emlab import boardflow,cutout,excellon,gerber,ipc


def job(name):
    return json.loads(Path(f"examples/{name}.json").read_text())


@pytest.mark.parametrize("name,count",[("gerber_vias",2),("gerber_stacked",4),("ipc_stacked",4)])
def test_fabrication_to_touchstone(tmp_path,name,count):
    r=boardflow.solve(job(name),tmp_path)
    network=skrf.Network(tmp_path/"channel.s4p")
    assert network.s.shape==(3,4,4)
    assert r["max_singular_value"]<=1.000001
    np.testing.assert_allclose(network.s,network.s.transpose(0,2,1),atol=1e-8)
    inventory=json.loads((tmp_path/"import"/"via_inventory.json").read_text())
    assert len(inventory["vias"])==count
    assert all(v["span_type"]==("blind" if count==4 else "through") for v in inventory["vias"])
    assert all(bool(v["stacked_with"])==(count==4) for v in inventory["vias"])
    window=r["sections"][1]["details"]
    assert len(window["via_geometry"])==len(window["mesh"]["barrel_facets"])==count
    assert window["max_relative_residual"]<1e-8
    if count==4:
        assert all(v["model"]["fill"]=="copper" for v in window["via_geometry"])
    else:
        assert all(v["pad_diameters_mm"]["In1.Cu"]==0 for v in window["via_geometry"])


def test_excellon_modal_and_format(tmp_path):
    p=tmp_path/"test.drl"
    p.write_text("M48\nINCH,TZ,00.0000\nT02C0.01\n%\nT02\nX1000Y-500\nY1000\nM30\n")
    assert excellon.read(dict(file=p))==[("2",2.54,-1.27,.254),("2",2.54,2.54,.254)]
    for bad in ("G91","G85","M15","R3X1Y2"):
        p.write_text("M48\nMETRIC\nT01C0.2\n%\nT01\n"+bad+"\nM30")
        with pytest.raises(ValueError,match="Unsupported Excellon"):
            excellon.read(dict(file=p))


@pytest.mark.parametrize("failure",["wrong_net","no_plating","missing_land","duplicate","bad_span"])
def test_ambiguous_drill_rejected(tmp_path,failure):
    s=job("gerber_vias")["board"]
    drill=s["drills"][0]
    if failure=="no_plating":
        del drill["plated"]
    elif failure=="wrong_net":
        drill["tools"]={"1":{"net":"GND"}}
    elif failure=="missing_land":
        p=tmp_path/"bottom.gbr"
        p.write_text(Path(s["stackup"][-1]["file"]).read_text().replace("D03*","D02*"))
        s["stackup"][-1]["file"]=str(p)
    elif failure=="duplicate":
        s["drills"].append(drill.copy())
    else:
        drill["layers"]=["TOP","GND"]
    with pytest.raises(ValueError,match="net|land|plated|Overlapping"):
        gerber.solve(s,tmp_path)
    assert not (tmp_path/"imported.kicad_pcb").exists()


def test_resin_caps_and_taper():
    s=dict(job("transition"),mesh_mm=.51,frequency_hz=[1e9,2e9])
    models={"via1":dict(fill="copper",diameters_mm=[.24,.14]),
            "via2":dict(fill="resin",er=3.1,tan_delta=.015,cap_layers=["F.Cu"])}
    r=cutout.solve(dict(s,via_models=models))
    assert r["taper_diameters_mm"]=={"via1":[.24,.14]}
    assert any(m["name"]=="via2 resin" for m in r["dielectrics"])
    assert r["mesh"]["copper_facets"]["F.Cu via2 cap"]>0
    assert r["max_relative_residual"]<1e-8
    for bad in [dict(fill="resin"),dict(diameters_mm=[.3,.2]),dict(cap_layers=["In1.Cu"])]:
        with pytest.raises(ValueError):
            cutout.solve(dict(s,via_models={"via1":bad}))


def test_ipc_named_via_in_pad(tmp_path):
    s=job("ipc_vias")
    xml=Path(s["file"]).read_text()
    target='<Location x="15" y="-3"/><StandardPrimitiveRef id="via"/>'
    assert target in xml
    p=tmp_path/"pin.xml"
    p.write_text(xml.replace(target,target+'<PinRef componentRef="J1" pin="3"/>',1))
    result=ipc.solve(dict(s,file=str(p)),tmp_path)
    assert result["via_in_pad"]==["J1.3"]
    assert result["pins"]["J1.3"]["layers"]==["F.Cu"]
    assert not result["unresolved"]


@pytest.mark.parametrize("mesher",["extruded","gmsh"])
def test_unplated_opening_in_clearance(tmp_path,mesher):
    if mesher=="gmsh":
        pytest.importorskip("gmsh")
    s=job("transition")
    text=Path(s["board"]).read_text().rstrip()
    p=tmp_path/"mousebite.kicad_pcb"
    p.write_text(text[:-1]+'(footprint "NPTH" (layer "F.Cu") (at 4 2.5) '
                 '(pad "" np_thru_hole circle (at 0 0) (size .1 .1) (drill .1) (layers "*.Cu"))))')
    r=cutout.solve(dict(s,board=p,volume_mesher=mesher,frequency_hz=[2e9,3e9]))
    assert r["unplated_holes"]==1
    assert len(r["mesh"]["barrel_facets"])==2


def test_stacked_gmsh(tmp_path):
    pytest.importorskip("gmsh")
    s=job("ipc_stacked")
    s["window"].update(volume_mesher="gmsh",curve_tolerance_mm=.012)
    result=boardflow.solve(s,tmp_path)
    window=result["sections"][1]["details"]
    assert window["max_relative_residual"]<1e-8
    assert window["mesh"]["mean_ratio"]["minimum"]>.01


def test_controlled_depth_files_match_ipc_source_coordinates(tmp_path):
    from emlab.board import Board
    ipc.solve(job("ipc_extended"),tmp_path)
    inventory=json.loads((tmp_path/"via_inventory.json").read_text())
    p=tmp_path/"tool.drl"
    p.write_text("M48\nMETRIC\nT01C0.55\n%\nT01\nX15.0Y-3.0\nM30\n")
    jobs=[dict(file=p,from_layer="TOP",stop_layer="P1",stub_mm=.04),
          dict(file=p,from_layer="BOTTOM",stop_layer="P2",stub_mm=.02)]
    overrides=excellon.backdrills(inventory,jobs)
    board=Board(dict(board=tmp_path/"imported.kicad_pcb",via_padstacks=overrides)).build({"VDD","GND"})
    assert board.barrels[0].plated_layers==["In1.Cu","In2.Cu"]
    assert len(board.barrels[0].backdrills)==2
    with pytest.raises(ValueError,match="Duplicate"):
        excellon.backdrills(inventory,jobs+jobs)
    p.write_text(p.read_text().replace("Y-3.0","Y3.0"))
    with pytest.raises(ValueError,match="Unmatched"):
        excellon.backdrills(inventory,jobs)


def test_import_plan_only(tmp_path):
    data=boardflow.solve(job("gerber_vias"),tmp_path,plan_only=True)
    assert len(data["channel"]["sections"])==3
    assert (tmp_path/"route_plan.json").exists()
    assert not (tmp_path/"channel.s4p").exists()
