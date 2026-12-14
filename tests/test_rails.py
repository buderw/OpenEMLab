from pathlib import Path
import json
import xml.etree.ElementTree as ET
import pytest
from emlab.rails import solve


def example():
    return json.loads(Path("examples/rails.json").read_text())


def test_dc_paths():
    r=solve(example())
    assert r["violations"]==0
    assert r["total_loss_W"]==pytest.approx(.473)
    aux,core=r["rails"]["Aux"],r["rails"]["Core"]
    assert aux["loads"]["Clock"]["voltage_V"]==pytest.approx(1.79)
    assert core["branches"]["R1"]["r_ohm"]==pytest.approx(.005)
    assert core["branches"]["R1"]["limit_A"]==pytest.approx(8)
    assert core["branches"]["L2"]["power_W"]==pytest.approx(.064)
    assert core["branches"]["WB"]["drop_V"]==pytest.approx(.024)
    assert core["branches"]["Return"]["drop_V"]==pytest.approx(.016)
    assert abs(core["power_residual_W"])<1e-10 and core["max_kcl_error_A"]<1e-10
    assert core["sense_trials"][0]["violations"]==2
    reg=core["regulators"]["VR1"]
    assert reg["sense"]==["die","gnd"]
    assert reg["sense_V"]==pytest.approx(1.092)
    assert reg["phases"]["A"]["output_to_sense_V"]==pytest.approx(.058)
    assert core["loads"]["I/O"]["sense_to_load_V"]==pytest.approx(-.006)
    assert core["loads"]["I/O"]["voltage_V"]==pytest.approx(1.098)


def test_different_worst_cases():
    r=solve(example())
    stress=r["rails"]["Core"]["worst_case"]
    assert stress["CPU"]["min_V"]==pytest.approx(1.088)
    assert sum(stress["CPU"]["currents_A"].values())==pytest.approx(12)
    assert stress["I/O"]["min_V"]==pytest.approx(1.047)
    assert stress["I/O"]["currents_A"]==pytest.approx({"CPU":3,"I/O":5})
    assert stress["I/O"]["below_min"] and not stress["CPU"]["below_min"]
    assert "1.047" in r["warnings"][-1]


def test_overload():
    spec=example()
    spec["rails"][0]["branches"][2]["rating_W"]=.005
    result=solve(spec)
    assert result["violations"]==1
    assert result["rails"]["Core"]["branches"]["R1"]["over_limit"]
    assert "No load vector" in result["rails"]["Core"]["stress"]


def test_sharing_and_exports(tmp_path):
    spec=example()
    spec["rails"][0]["regulators"][0]["phases"][1]["weight"]=3
    spec["rails"][1]["name"]="<Aux>"
    result=solve(spec,tmp_path)
    phases=result["rails"]["Core"]["regulators"]["VR1"]["phases"]
    assert phases["A"]["current_A"]==pytest.approx(2)
    assert phases["B"]["current_A"]==pytest.approx(6)
    ET.parse(tmp_path/"tree.svg")
    assert "&lt;Aux&gt;" in (tmp_path/"report.html").read_text(encoding="utf8")
    deck=(tmp_path/"rails.cir").read_text().splitlines()
    assert deck[-2:]==[".op",".end"]
    assert "Fshare0_0_1 n0_5 0 Vref0_0 3" in deck
    assert "Hdrop0_0 n0_4 c0_0 Vref0_0 0.0040000000000000001" in deck
    assert sum(row.startswith("R") for row in deck)==6


def test_multi_regulator():
    spec=example()
    rail=spec["rails"][1]
    rail["branches"].append(dict(name="R3",nodes=["other","pin"],r_ohm=.02))
    rail["regulators"].append(dict(name="other",phases=[dict(name="A",nodes=["other","0"])],set_V=1.8))
    rail["loads"][0]["regulator"]="VR2"
    r=solve(spec)["rails"]["Aux"]
    assert r["regulators"]["VR2"]["total_A"]==pytest.approx(.25)
    assert r["regulators"]["other"]["total_A"]==pytest.approx(.25)
    assert r["loads"]["Clock"]["voltage_V"]==pytest.approx(1.795)


@pytest.mark.parametrize("key,val",[("temperature_C",101),("rating_W",-1),("kind","capacitor"),
                                    ("table_C_ohm",[[90,.1],[70,.2]])])
def test_bad_component(key,val):
    data=example()
    data["rails"][0]["branches"][2][key]=val
    with pytest.raises(ValueError):
        solve(data)


def test_invalid_nodes():
    data=example()
    rail=data["rails"][0]
    rail["regulators"][0]["sense_candidates"]=[["bad","0"]]
    with pytest.raises(ValueError,match="sense"):
        solve(data)
    rail["regulators"][0]["sense_candidates"]=[["bus","0"]]
    rail["branches"].append(dict(name="island",nodes=["x","y"],r_ohm=1))
    with pytest.raises(ValueError,match="solvable"):
        solve(data)
