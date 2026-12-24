"""Internal plane wave equations, geometry matching and board orientation."""
import json
from pathlib import Path

import numpy as np
import pytest
import skrf

from emlab import bankio,boardflow,plane_coupling,route_frame
from emlab.board import Board


def job():
    return json.loads(Path("examples/boardflow_returns.json").read_text())


def test_throughs_with_mutual_impedance():
    # Two series locations on ideal throughs carry identical forward currents.
    eye=np.eye(2)
    through=np.kron([[0,1],[1,0]],eye).astype(complex)[None]
    coupling=np.array([[8,1,3,.5],[1,7,.2,2],[3,.2,6,.3],[.5,2,.3,5]])
    mapping=np.vstack([eye,eye])
    z=mapping.T@coupling@mapping
    result,err=plane_coupling.distributed([through]*3,[1,2],coupling[None],50)
    trans=np.linalg.solve(100*eye+z,100*eye)
    expected=np.block([[eye-trans,trans],[trans,eye-trans]])
    np.testing.assert_allclose(result[0],expected,atol=1e-12)
    assert err<1e-12


def test_zero_impedance_matches_direct_cascade():
    rng=np.random.default_rng(91)
    blocks=[(rng.normal(size=(3,4,4))+1j*rng.normal(size=(3,4,4)))*.1 for _ in range(5)]
    expected=blocks[0]
    for block in blocks[1:]:
        expected=bankio.cascade(expected,block)
    result,_=plane_coupling.distributed(blocks,[2,4],np.zeros((3,4,4)),50)
    np.testing.assert_allclose(result,expected,atol=1e-13)


def test_routed_feedback(tmp_path):
    r=boardflow.solve(job(),tmp_path)
    plan=json.loads((tmp_path/"route_plan.json").read_text())
    assert [v["weight"] for v in plan["via_contacts"]]==[1,-1,1,-1]
    assert len(plan["channel"]["internal_plane"]["plane"]["shunts"])==2
    info=json.loads((tmp_path/"internal_plane.json").read_text())
    assert info["joins"]==[2,4]
    assert info["connection_residual"]<1e-10
    assert r["internal_plane"]["peak_complex_change"]>1e-5
    s=skrf.Network(tmp_path/"channel.s4p").s
    original=skrf.Network(tmp_path/"uncoupled.s4p").s
    assert np.max(abs(s-original))==pytest.approx(info["peak_complex_change"])
    np.testing.assert_allclose(s,s.transpose(0,2,1),atol=1e-7)
    assert np.linalg.svd(s,compute_uv=False).max()<=1.00001


def test_rotation_preserves_network(tmp_path):
    source=json.loads(Path("examples/boardflow.json").read_text())
    boardflow.solve(source,tmp_path/"control")
    rotated=route_frame.rotate(Board(source),-45,tmp_path/"input")
    boardflow.solve(dict(source,board=rotated,route_angle_deg="auto"),tmp_path/"rotated")
    a,b=[skrf.Network(tmp_path/name/"channel.s4p").s for name in ("control","rotated")]
    np.testing.assert_allclose(a,b,atol=1e-6)


def test_tee_interior_to_stroke(tmp_path):
    s=json.loads(Path("examples/boardflow.json").read_text())
    raw=Path("examples/board_pair.kicad_pcb").read_text().rstrip()
    p=tmp_path/"tee.kicad_pcb"
    p.write_text(raw[:-1]+'(segment (start 25 10) (end 25 9.3) (width .22) (layer "F.Cu") (net 1)))')
    s["board"]=str(p)
    with pytest.raises(ValueError):
        boardflow.plan(s,tmp_path)
    r=boardflow.solve(dict(s,open_stubs=True),tmp_path)
    assert [a["type"] for a in r["sections"]]==["kicad","cutout","kicad"]
    data=json.loads((tmp_path/"route_plan.json").read_text())
    assert len(data["routes"]["DP+"]["open_stubs"])==1


def test_missing_stitch_and_no_layer_change(tmp_path):
    s=job()
    del s["via_coupling"]["stitch"]
    with pytest.raises(ValueError,match="stitch"):
        boardflow.plan(s,tmp_path)
    s=job()
    s["via_coupling"]["layer_weights"]={"F.Cu":.5,"B.Cu":.5}
    with pytest.raises(ValueError,match="No routed vias"):
        boardflow.plan(s,tmp_path)


def test_coupled_bank_export(tmp_path):
    s=json.loads(Path("examples/boardflow_return_bank.json").read_text())
    results=boardflow.solve(s,tmp_path)
    assert results["port_count"]==8
    assert len(results["internal_plane"]["incidence"])==8
    assert results["reciprocity_error"]<1e-7
    assert results["max_singular_value"]<=1.00001
    assert "delta_PSFEXT_dB" in (tmp_path/"plane_impact.csv").read_text()
    assert (tmp_path/"uncoupled.s8p").exists()
    assert (tmp_path/"channel.s8p").exists()
