import json
from pathlib import Path

import numpy as np
import pytest

from emlab import allegro, bankio, cutout, ipc, layout, odb, osfp


def spec(name):
    return json.loads(Path(f"examples/{name}.json").read_text())


def test_pair_names():
    names=["TX10_P","TX10_N","TX2_P","TX2_N","USB+","USB-","RXP0","RXN0",
           "DQS_P[1]","DQS_N[1]","UP","UN","CLK_P","abc"]
    assert layout.candidates(names)==[["DQS_P[1]","DQS_N[1]"],["RXP0","RXN0"],
                                       ["TX2_P","TX2_N"],["TX10_P","TX10_N"],["USB+","USB-"]]


@pytest.mark.parametrize("module,name",[(ipc,"ipc_vias"),(allegro,"allegro"),(odb,"odb")])
def test_import_then_inspect(module,name,tmp_path):
    module.solve(spec(name),tmp_path)
    r=layout.solve({"board":str(tmp_path/"imported.kicad_pcb")},tmp_path)
    assert r["net_count"]>=2
    if name=="ipc_vias":
        assert r["pin_count"]==4 and len(r["drills"])==2
    if name=="allegro":
        assert r["pair_candidates"]==spec("osfp")["sections"][0]["nets"]


def test_escaped_net_names(tmp_path):
    path=tmp_path/"test.kicad_pcb"
    path.write_text(Path("examples/eight.kicad_pcb").read_text().replace("TX1_P","</script><fake>"))
    layout.solve(dict(board=str(path)),tmp_path)
    assert "<fake>" not in (tmp_path/"report.html").read_text(encoding="utf8")


def test_fullwave_bank_with_automatic_planes(tmp_path):
    job=spec("bank3d")
    section=job["sections"][0]
    for end in ("near","far"):
        del section[end+"_layers"]
    result=osfp.solve(job,tmp_path)
    details=result["sections"][0]["details"]
    assert details["max_relative_residual"]<1e-7
    assert len(details["ports"])==32
    assert {p["reference"] for p in details["ports"]}=={"B.Cu"}
    assert result["max_singular_value"]<1.00001
    assert result["reciprocity_error"]<1e-7
    _,s,_=bankio.read(dict(file=tmp_path/"channel.s32p",order=list(range(1,33))),None,50)
    assert np.all(abs(s[:,16,0])>.9)
    assert np.any(abs(s[:,18,0])>1e-8)
    assert (tmp_path/"field.vtu").exists()


def test_automatic_transition(tmp_path):
    job=spec("transition")
    del job["near_layers"],job["far_layers"]
    ports=cutout.solve(job,tmp_path)["ports"]
    assert [r["signal"] for r in ports]==["F.Cu","F.Cu","B.Cu","B.Cu"]
    assert all(r["reference"]=="In1.Cu" for r in ports)
    with pytest.raises(ValueError,match="port layer choices"):
        cutout.solve(dict(job,reference_net="bad"))
