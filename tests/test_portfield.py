"""Public synthetic geometries only. No external solver data required."""
from pathlib import Path
import json
import numpy as np
import pytest
from emlab import cutout, network, pair, hybrid, osfp, ipc
from emlab.board import Board


def example(name):
    return json.loads(Path(f"examples/{name}.json").read_text())


def matrix(r):
    return np.array(r["s_real"])+1j*np.array(r["s_imag"])


def test_two_plane_control():
    job=example("port_control")
    model=pair.solve(dict(kind="stripline",width_mm=.24,gap_mm=.56,height_mm=.15,
        top_height_mm=.15,thickness_mm=0,length_mm=4,er=4.1,tan_delta=0,
        rho_ohm_m=0,cells_per_height=24,frequency_hz=job["frequency_hz"]))
    def modal(r):
        return network.T@matrix(r)@network.T.T
    target=modal(model)
    actual=cutout.solve(job)
    s=modal(actual)
    assert all(len(p["references"])==2 for p in actual["ports"])
    assert actual["max_relative_residual"]<1e-7
    assert np.max(abs(s[:,1,0]-target[:,1,0]))<.035
    assert np.max(abs(s[:,0,0]-target[:,0,0]))<.08
    np.testing.assert_allclose(s.transpose(0,2,1),s,atol=1e-9)
    np.testing.assert_allclose(s.conj().transpose(0,2,1)@s,np.broadcast_to(np.eye(4),s.shape),atol=1e-8)
    refined=cutout.solve(example("port_refined"))
    assert refined["mesh"]["tetrahedra"]==actual["mesh"]["tetrahedra"]
    tuned=modal(refined)
    for idx in [0,1]:
        assert np.max(abs(tuned[:,idx,0]-target[:,idx,0])) < .007
    np.testing.assert_allclose(tuned.transpose(0,2,1),tuned,atol=1e-9)
    np.testing.assert_allclose(tuned.conj().transpose(0,2,1)@tuned,np.broadcast_to(np.eye(4),s.shape),atol=1e-8)
    for end in refined["ports"][::2]:
        info=end["port_refinement"]
        levels=info["levels"]
        assert len(levels)==4 and levels[-1]["triangles"]==64*levels[0]["triangles"]
        T=np.array(info["current_transform"])
        np.testing.assert_allclose(T.T@levels[0]["impedance_ohm"]@T,levels[-1]["impedance_ohm"])
        for left,right in zip(levels,levels[1:]):
            assert left["differential_ohm"]<right["differential_ohm"]
    coarse=cutout.solve(dict(job,cells_per_ply=1,edge_refinement_mm=[.075]))
    assert np.max(abs(s[:,0,0]-target[:,0,0]))<np.max(abs(modal(coarse)[:,0,0]-target[:,0,0]))


def test_split_and_auto():
    job=dict(example("port_control"),cells_per_ply=1,edge_refinement_mm=[.085],port_mode="auto")
    auto=cutout.solve(job)
    assert auto["ports"][0]["port_mode"]=="quasi_tem"
    split=cutout.solve(dict(job,port_mode="split"))
    assert all(p["port_mode"]=="split" for p in split["ports"])
    assert np.linalg.svd(matrix(split),compute_uv=False).max()<1.00001
    with pytest.raises(ValueError,match="split"):
        cutout.solve(dict(example("cutout"),port_mode="split"))


def test_sidewalls_workers_and_interpolation():
    job=dict(example("cutout"),mesh_mm=.55,cells_per_ply=1,
             frequency_hz=np.linspace(1e9,2e9,11).tolist(),sidewalls="radiation",tan_delta=0)
    direct=cutout.solve(dict(job,frequency_workers=2,factorization="pivoted"))
    s=matrix(direct)
    assert np.linalg.svd(s,compute_uv=False).max()<=1.000001
    assert np.linalg.norm(s[0,:,0])<1-1e-7
    fast=cutout.solve(dict(job,adaptive_sweep=dict(initial_samples=2,tolerance=.01)))
    assert fast["adaptive_sweep"]["interpolated_samples"]>0
    np.testing.assert_allclose(matrix(fast),s,atol=.01)
    with pytest.raises(ValueError,match="sidewalls"):
        cutout.solve(dict(job,sidewalls="unknown"))


def test_thick_foil():
    spec=dict(example("port_control"),cells_per_ply=1,finite_foil=True,edge_refinement_mm=[.075])
    with pytest.raises(ValueError,match="foil_fill"):
        cutout.solve(spec)
    thick=cutout.solve(dict(spec,foil_fill={"In1.Cu":{"er":4.1,"tan_delta":0}}))
    assert thick["mesh"]["pec_volume_cells"]>0
    assert np.linalg.svd(matrix(thick),compute_uv=False).max()<1.00001
    assert thick["max_relative_residual"]<1e-7


def test_bare_and_backdrilled_barrel(tmp_path):
    spec=example("transition")
    text=Path(spec["board"]).read_text().replace('"B.Cu"','"In2.Cu"')
    text=text.replace('(31 "In2.Cu" signal)','(2 "In2.Cu" signal) (31 "B.Cu" signal)')
    text=text.replace('(layer "In2.Cu" (type "copper") (thickness 0.018))',
        '(layer "In2.Cu" (type "copper") (thickness 0.018)) '
        '(layer "dielectric 3" (type "core") (thickness 0.22) (epsilon_r 4.1) (loss_tangent 0)) '
        '(layer "B.Cu" (type "copper") (thickness 0.018))')
    text=text.replace('(layers "F.Cu" "In2.Cu")','(layers "F.Cu" "B.Cu")')
    path=tmp_path/"drills.kicad_pcb"
    path.write_text(text)
    via=dict(pad_diameters_mm={"In1.Cu":0},backdrill=dict(from_layer="B.Cu",
             stop_layer="In2.Cu",diameter_mm=.38,stub_mm=.06))
    spec.update(board=str(path),far_layers=["In2.Cu","In1.Cu"],mesh_mm=.8,
                bounds_mm=[3,1.1,5,3.9],frequency_hz=[1e9,2e9],
                via_padstacks={"via1":via,"via2":via})
    r=cutout.solve(spec)
    assert len(r["mesh"]["barrel_facets"])==2
    assert all(v["tip_depth_mm"]==pytest.approx(.36) for v in r["via_geometry"])
    assert "In1.Cu DP+" not in r["mesh"]["copper_facets"]
    assert r["max_relative_residual"]<1e-7


def test_hybrid_geometry():
    item=example("hybrid")["sections"][0]
    parts=hybrid.expand(item)
    assert [s["type"] for s in parts]==["kicad","cutout","kicad"]
    assert parts[0]["line_bounds_mm"][2]==parts[1]["bounds_mm"][0]
    assert parts[1]["bounds_mm"][2]==parts[2]["line_bounds_mm"][0]
    with pytest.raises(ValueError,match="Nonuniform|single signal"):
        hybrid.expand(dict(item,via_margin_mm=.15))


def test_ipc_variable_pad_diameters(tmp_path):
    job=example("ipc_vias")
    text=Path(job["file"]).read_text()
    text=text.replace('<EntryStandard id="via">','<EntryStandard id="small"><Circle diameter="720"/></EntryStandard><EntryStandard id="via">')
    text=text.replace('layerRef="BOTTOM" padUse="REGULAR"><Location x="0" y="0"/><StandardPrimitiveRef id="via"',
                      'layerRef="BOTTOM" padUse="REGULAR"><Location x="0" y="0"/><StandardPrimitiveRef id="small"')
    start=text.index('<LayerFeature layerRef="BOTTOM"')
    text=text[:start]+text[start:].replace('StandardPrimitiveRef id="via"','StandardPrimitiveRef id="small"')
    path=tmp_path/"pcb.xml"
    path.write_text(text)
    ipc.solve(dict(job,file=str(path)),tmp_path)
    board=Board(dict(board=tmp_path/"imported.kicad_pcb")).build({"VDD","GND"})
    assert board.barrels[0].pad_diameters_mm==pytest.approx({"F.Cu":.9,"B.Cu":.72})

def test_hybrid_sweep_includes_transition(tmp_path):
    job=example("hybrid")
    result=osfp.solve(job,tmp_path)
    assert [s["type"] for s in result["sections"]]==["kicad","cutout","kicad"]
    assert result["sections"][0]["details"]["route_metadata"]["layer"]=="F.Cu"
    transition=result["sections"][1]["details"]
    assert len(transition["mesh"]["barrel_facets"])==16
    assert result["sections"][2]["details"]["route_metadata"]["layer"]=="B.Cu"
    assert result["max_singular_value"]<1.00001
    assert result["reciprocity_error"]<1e-7
    assert transition["max_relative_residual"]<1e-7


def test_sparse_fallback(monkeypatch):
    direct=cutout.splu
    def force_pivot(A,**kwargs):
        if "diag_pivot_thresh" in kwargs:
            raise RuntimeError("synthetic pivot failure")
        return direct(A,**kwargs)
    monkeypatch.setattr(cutout,"splu",force_pivot)
    job=dict(example("cutout"),mesh_mm=.55,cells_per_ply=1,frequency_hz=[1e9,2e9])
    actual=cutout.solve(job)
    assert actual["pivot_fallback_indices"]==[0,1]
    expected=cutout.solve(dict(job,factorization="pivoted"))
    np.testing.assert_allclose(matrix(actual),matrix(expected),atol=1e-10)


@pytest.mark.parametrize("levels,mode",[(True,"auto"),(1.5,"auto"),(-1,"auto"),(4,"auto"),(1,"split")])
def test_invalid_port_refinements(levels,mode):
    with pytest.raises(ValueError,match="port_refinements"):
        cutout.solve(dict(example("port_control"),cells_per_ply=1,port_mode=mode,port_refinements=levels))


def test_coupled_transform_permutation():
    from emlab.port_refine import _congruence
    a=np.array([[50.,6.,2.],[6.,40.,4.],[2.,4.,37.]])
    b=np.array([[55.,4.,1.],[4.,44.,1.],[1.,1.,42.]])
    t=_congruence(a,b)
    np.testing.assert_allclose(t.T@a@t,b)
    np.testing.assert_allclose(_congruence(a[::-1,::-1],b[::-1,::-1]),t[::-1,::-1])
