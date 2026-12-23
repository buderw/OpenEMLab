import json
from pathlib import Path

import numpy as np
import pytest

from emlab import adaptive, boardflow, cutout, plane_coupling


def job(name):
    return json.loads(Path(f"examples/{name}.json").read_text())


def matrix(r):
    return np.array(r["s_real"])+1j*np.array(r["s_imag"])


def test_aaa_resonance_and_paired_control():
    f = np.linspace(1,2,101)
    x = .7/(1+20j*(f-1.36))
    s = x[:,None,None]*np.array([[0,1],[1,0]])
    expected = np.stack((s,s*.95),axis=1)
    result,info = adaptive.sweep(f,expected.__getitem__,dict(interpolation="aaa"),paired=True)
    assert info["direct_samples"]<20
    np.testing.assert_allclose(result,expected,atol=2e-11)
    assert np.linalg.svd(result,compute_uv=False).max()<=1+1e-12


def test_pardiso_against_superlu():
    pytest.importorskip("pypardiso")
    spec = dict(job("cutout"),mesh_mm=.6,frequency_hz=[2e9,4e9])
    ref = cutout.solve(spec)
    test = cutout.solve(dict(spec,factorization="pardiso"))
    assert test["max_relative_residual"]<1e-8
    np.testing.assert_allclose(matrix(test),matrix(ref),atol=1e-8)


def test_gmsh_two_local_stubs(tmp_path):
    pytest.importorskip("gmsh")
    s=json.loads(Path('examples/cutout.json').read_text())
    s.update(near_layers=["In1.Cu","F.Cu"],far_layers=["In1.Cu","F.Cu"],mesh_mm=.5,frequency_hz=[2e9,4e9],port_mode="single",cells_per_ply=1,curve_tolerance_mm=.015)
    p=tmp_path/'stitch.kicad_pcb'
    p.write_text(Path("examples/stackup.kicad_pcb").read_text().rstrip()[:-1]+'(via (at 14 9.55) (size .36) (drill .16) (layers "F.Cu" "B.Cu") (net 3)))')
    s.update(board=str(p),volume_mesher="gmsh",via_padstacks={'via1':{'backdrills':[dict(from_layer='F.Cu',stop_layer="In1.Cu",diameter_mm=.26,stub_mm=.035),dict(from_layer='B.Cu',stop_layer='In2.Cu',diameter_mm=.30,stub_mm=.08)]}})
    r=cutout.solve(s)
    assert r["mesh"]["barrel_facets"]["via1"]>0
    assert r["via_geometry"][0]["tip_depths_mm"]==pytest.approx([.145,.38])
    assert r["max_relative_residual"]<1e-8
    extruded=cutout.solve(dict(s,volume_mesher="extruded"))
    assert r["mesh"]["tetrahedra"]<extruded["mesh"]["tetrahedra"]
    region=dict(bounds_mm=[12,9.75,16,10.65],z_mm=[0,.3],pitch_mm=.2)
    refined=cutout.solve(dict(s,refine=[region]))
    assert np.max(abs(matrix(refined)-matrix(extruded))) < .08
    assert np.max(abs(matrix(refined)-matrix(extruded))) < np.max(abs(matrix(r)-matrix(extruded)))


def test_pin_launch(tmp_path):
    s=json.loads(Path('examples/wave_port.json').read_text())
    p=tmp_path/'launch.kicad_pcb'
    p.write_text(Path("examples/board_pair.kicad_pcb").read_text().rstrip()[:-1]+"""
    (footprint "Test" (layer "F.Cu") (at 10 10)
     (property "Reference" "J1")
     (pad "1" smd rect (at 0 0) (size .4 .29) (layers "F.Cu") (net 1))
     (pad "2" smd rect (at 0 .42) (size .4 .29) (layers "F.Cu") (net 2)))
    (via (at 10 9.55) (size .38) (drill .18) (layers "F.Cu" "B.Cu") (net 3)))""")
    s.update(board=str(p),bounds_mm=[9.5,9.1,12,11.3],port_mode="single",port_refinements=0,air_mm=.25,mesh_mm=.4,cells_per_ply=1,frequency_hz=[1e9,2e9],curve_tolerance_mm=.012,launch_ports={"near":[dict(pin="J1.1"),dict(pin="J1.2")]})
    r=cutout.solve(s)
    assert r["ports"][0]["return_pin"]=="via1"
    path=np.array(r["ports"][0]["path_mm"])
    assert path[1,2]<path[0,2] and path[-2,2]<path[-1,2]
    assert abs(matrix(r)[:,2,0]).min()>.9
    np.testing.assert_allclose(matrix(r),matrix(r).transpose(0,2,1),atol=1e-8)
    channel=dict(board=str(p),nets=[s["nets"]],reference_net="GND",launch_ports=s["launch_ports"],
                 window=dict(mesh_mm=.4,air_mm=.25,curve_tolerance_mm=.012),
                 line=dict(cells_per_height=12),frequency_hz=[1e9,2e9,3e9],baud_GBd=4)
    result=boardflow.solve(channel,tmp_path/"launch")
    assert [r["type"] for r in result["sections"]]==["cutout","kicad"]
    with pytest.raises(ValueError,match="match the signal"):
        cutout.solve(dict(s,launch_ports={"near":[dict(pin="J1.2"),dict(pin="J1.1")]}))


def test_series_coupling_and_through():
    s=np.array([[[0,1],[1,0]]],complex)
    z=np.array([[[20,0],[0,0]]])
    np.testing.assert_allclose(plane_coupling.connect(s,z,50),np.array([[[1,5],[5,1]]])/6)
    with pytest.raises(ValueError,match="incidence"):
        plane_coupling.impedance(dict(plane=job("planes"),incidence=[[1]]),[1,2],2)


def test_external_plane_couples_matched_channels():
    f=[1e8,1.8e8,4e8]
    cfg=dict(plane=job("planes"),incidence=[[1,0,0,0],[0,1,0,0]])
    z,info=plane_coupling.impedance(cfg,f,4)
    assert info["residual"]<1e-7
    s=plane_coupling.connect(np.zeros_like(z),z,50)
    assert abs(s[:,0,1]).max()>1e-6
    np.testing.assert_allclose(s,s.transpose(0,2,1),atol=1e-10)
    assert np.linalg.svd(s,compute_uv=False).max()<1


@pytest.mark.parametrize("name",["boardflow","boardflow_ipc"])
def test_routed_hybrid(tmp_path,name):
    s=job(name)
    if name=="boardflow":
        s["plane_coupling"]=dict(plane=job("planes"),incidence=[[1,0,-1,0],[0,1,0,-1]])
    result=boardflow.solve(s,tmp_path)
    assert [r["type"] for r in result["sections"]]==["kicad","cutout","kicad"]
    plan=json.loads((tmp_path/"route_plan.json").read_text())
    assert len(plan["routes"])==2
    assert (tmp_path/"channel.s4p").is_file()
    if name=="boardflow":
        assert result["plane_coupling"]["peak_series_ohm"]>0
        assert any(t["kind"]=="via" for t in plan["routes"]["DP+"]["primitives"])


def test_boardflow_bank_readback(tmp_path):
    import skrf
    result=boardflow.solve(job("boardflow_bank"),tmp_path)
    net=skrf.Network(tmp_path/result["channel_file"])
    assert net.s.shape==(3,32,32)
    assert np.max(abs(net.s-net.s.transpose(0,2,1)))<1e-8
    assert np.linalg.svd(net.s,compute_uv=False).max()<1.000001


def test_aaa_foil_loss_direct_reference():
    spec=dict(job("foil_loss"),frequency_hz=np.linspace(1e9,4e9,41).tolist(),port_refinements="auto")
    direct=cutout.solve(spec)
    result=cutout.solve(dict(spec,frequency_workers=3,
                             adaptive_sweep=dict(interpolation="aaa",tolerance=.001)))
    assert result["adaptive_sweep"]["direct_samples"]<20
    assert np.max(abs(matrix(result)-matrix(direct)))<1e-6
    for key in ("smooth_real","smooth_imag"):
        np.testing.assert_allclose(result[key],direct[key],atol=1e-6)


def test_arc_and_branch_audit(tmp_path):
    from emlab.board import Board
    path=tmp_path/"bend.kicad_pcb"
    raw=Path("examples/transition.kicad_pcb").read_text()
    arc=raw.replace("(segment (start 2.5 1.8) (end 2.8 2.1)",
                    "(arc (start 2.5 1.8) (mid 2.712132 1.887868) (end 2.8 2.1)")
    path.write_text(arc)
    route=boardflow.trace(Board(dict(board=path)).build({"DP+"}),"DP+")
    assert route["primitives"][1]["length_mm"]==pytest.approx(.15*np.pi,abs=.001)
    path.write_text(arc.rstrip()[:-1]+'(segment (start 2.5 1.8) (end 2.5 1) (width .24) (layer "F.Cu") (net 1)))')
    with pytest.raises(ValueError,match="unbranched"):
        boardflow.trace(Board(dict(board=path)).build({"DP+"}),"DP+")
