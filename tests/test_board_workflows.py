"""Regression checks for shared board import, topology and hybrid solves."""
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
import pytest

from emlab import hybrid, ipc, layout
from emlab.__main__ import arguments, run


def sample(name):
    return json.loads(Path("examples",name+".json").read_text())


def execute(tmp_path, kind, spec):
    source = tmp_path/"input.json"
    source.write_text(json.dumps(spec))
    run(arguments([kind, str(source), "-o", str(tmp_path)]))
    return json.loads((tmp_path/"summary.json").read_text())


def test_ipc_material_to_hot_copper(tmp_path):
    result = execute(tmp_path, "solid", sample("ipc_heat"))
    graph = json.loads((tmp_path/"connectivity.json").read_text())
    assert graph["sha256"] == result["board"]["sha256"]
    assert not graph["split_nets"] and not graph["unresolved"]
    power = graph["nets"]["VDD"]
    assert power["components"][0]["pins"] == ["J1.1","J2.1"]
    assert power["components"][0]["barrels"] == ["via1"]
    assert sum(v["track_mm"] for v in power["layers"].values()) == pytest.approx(26)
    assert power["layers"]["B.Cu"]["foil_volume_mm3"] > 0
    assert result["checks"]["relative_heat_balance"] < 1e-6
    assert result["checks"]["relative_power"] < 1e-6
    assert result["drop_V"] == pytest.approx(.05061,rel=.01)
    assert 33 < result["thermal"]["steady_peak_C"] < 35
    row = json.loads((tmp_path/"import_summary.json").read_text())["stackup"][1]
    assert (row["material_source"],row["er"],row["tan_delta"],row["reference_hz"]) == (
        "SpecRef",4.05,.013,1e9)
    assert (tmp_path/"import_report.html").is_file()


def test_spec_override_and_conflicts(tmp_path):
    xml = Path("examples/ipc_materials.xml").read_text()
    path = tmp_path/"spec.xml"
    path.write_text(xml.replace('value="0.013"', 'unit="PERCENT" value="1.3"'))
    assert ipc.solve(dict(file=path))["stackup"][1]["tan_delta"] == pytest.approx(.013)
    path.write_text(xml.replace('refValue="1000000000"', 'refValue="2000000000"',1))
    with pytest.raises(ValueError,match="matched"):
        ipc.solve(dict(file=path))
    override = ipc.solve(dict(file=path, dielectrics={"CORE":dict(er=3.8,tan_delta=.01)}))
    assert override["stackup"][1]["material_source"] == "study"
    assert override["stackup"][1]["er"] == 3.8
    path.write_text(xml.replace('id="CORE_MATERIAL"', 'id="MISSING"'))
    with pytest.raises(ValueError,match="Missing"):
        ipc.solve(dict(file=path))


def test_odb_direct_pair(tmp_path):
    result = execute(tmp_path, "route", dict(board=dict(format="odb",**sample("odb")),
                     nets=["DP+","DP-"],reference_net="GND",frequency_hz=[1e9,2e9]))
    assert result["board_import"]["format"] == "odb"
    assert (tmp_path/"channel.s4p").is_file()


def test_split_net(tmp_path):
    spec = sample("autopair")
    board = tmp_path/"broken.kicad_pcb"
    board.write_text(Path(spec["board"]).read_text().replace("(end 2.5 1.8)", "(end 2 1.8)"))
    result = layout.solve(dict(board=str(board)),tmp_path)
    assert result["split_nets"] == ["DP+"]
    spec["board"] = str(board)
    spec.pop("frequency_hz")
    spec.pop("feature_margin_mm")
    with pytest.raises(ValueError,match="Disconnected"):
        hybrid.expand(dict(spec,windows_mm=[[1.75,5.0]]),single=True)


def test_autopair(tmp_path):
    spec = sample("autopair")
    result = execute(tmp_path,"autopair",spec)
    assert "Projected signal copper" in (tmp_path/"report.html").read_text(encoding="utf8")
    plan = result["route_plan"]
    assert plan["sha256"] == sha256(Path(spec["board"]).read_bytes()).hexdigest()
    a,b,c = plan["sections"]
    assert a["layer"] == "F.Cu" and c["layer"] == "B.Cu"
    assert b["method"] == "Maxwell" and b["max_relative_residual"] < 1e-6
    assert a["bounds_mm"][2] == b["bounds_mm"][0] < 2.5
    assert c["bounds_mm"][0] == b["bounds_mm"][2] > 4.24
    assert result["max_singular_value"] <= 1.000001
    from emlab import network
    f,s,z = network.read(tmp_path/"channel.s4p",[1,2,3,4])
    np.testing.assert_array_equal(f,spec["frequency_hz"])
    assert z == 50
    np.testing.assert_allclose(s,s.transpose(0,2,1),atol=1e-7)


def test_feature_windows_eight_pairs():
    item = sample("hybrid")["sections"][0]
    item.pop("via_margin_mm")
    parts = hybrid.expand(dict(item,feature_margin_mm=.6))
    assert [part["type"] for part in parts] == ["kicad","cutout","kicad"]
    assert len(parts[1]["nets"]) == 8
