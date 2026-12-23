import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
import shapely as sh

from emlab import cutout, shield


def coupon():
    layers = ["F.Cu", *(f"In{i}.Cu" for i in range(1, 7)), "B.Cu"]
    metal = {("GND", layer): sh.box(0, 0, 4, 2) for layer in layers[1:3] + layers[4:6]}
    metal["P", layers[3]] = sh.box(0, .6, 4, .8)
    metal["N", layers[3]] = sh.box(0, 1.2, 4, 1.4)
    board = SimpleNamespace(layers=layers, copper=metal.copy())
    spec = dict(nets=["P", "N"], reference_net="GND", bounds_mm=[0, 0, 4, 2],
                reduce_to_reference_planes=True)
    return board, metal, spec


def test_nearest_planes_preserve_original_board_and_exclude_external_vias():
    board, metal, spec = coupon()
    via = SimpleNamespace(layers=board.layers[6:])
    view, sheets, holes, audit = shield.reduce(board, metal, [(via, sh.Point(1, 1).buffer(.1))], spec)
    assert view.layers == ["In2.Cu", "In3.Cu", "In4.Cu"]
    assert audit["original_layers"] == board.layers and len(board.layers) == 8
    assert (audit["upper_plane"], audit["lower_plane"]) == ("In2.Cu", "In4.Cu")
    assert not holes and len(sheets) == 4 and len(metal) == 6


@pytest.mark.parametrize("original", [True, False])
def test_small_slot_in_either_geometry_disqualifies_plane(original):
    board, metal, spec = coupon()
    shapes = board.copper if original else metal
    key = "GND", "In2.Cu"
    shapes[key] = shapes[key].difference(sh.box(1, 0, 1.00001, .1))
    _, _, _, audit = shield.reduce(board, metal, [], spec)
    assert audit["upper_plane"] == "In1.Cu"


def test_through_via_rules_out_all_barriers():
    board, metal, spec = coupon()
    via = SimpleNamespace(layers=board.layers, net="GND")
    holes = [(via, sh.Point(1, 1).buffer(.1))]
    view, sheets, kept, audit = shield.reduce(board, metal, holes, spec)
    assert view is board and sheets is metal and kept is holes
    assert audit["upper_plane"] is audit["lower_plane"] is None
    assert audit["removed_layers"] == []


def test_entire_signal_span_is_retained():
    board, metal, spec = coupon()
    metal["P", "In6.Cu"] = sh.box(0, 0, 4, .1)
    view, _, _, audit = shield.reduce(board, metal, [], spec)
    assert view.layers == board.layers[2:]
    assert audit["lower_plane"] is None


def test_option_and_port_validation():
    board, metal, spec = coupon()
    spec.pop("reduce_to_reference_planes")
    assert shield.reduce(board, metal, [], spec)[3] is None
    with pytest.raises(ValueError, match="boolean"):
        shield.reduce(board, metal, [], dict(spec, reduce_to_reference_planes="false"))
    with pytest.raises(ValueError, match="near_layers"):
        shield.reduce(board, metal, [], dict(spec, reduce_to_reference_planes=True,
                                             near_layers=["In3.Cu", "F.Cu"]))


@pytest.mark.parametrize("conductor", ["pec", "perturbation"])
def test_reduced_cutout_matches_full_stack(conductor):
    spec = json.loads(Path("examples/cutout.json").read_text())
    spec.update(board="examples/stackup.kicad_pcb", near_layers=["In1.Cu", "F.Cu"],
                far_layers=["In1.Cu", "F.Cu"], port_mode="single", mesh_mm=.5,
                frequency_hz=[2e9, 5e9], cells_per_ply=1, conductor=conductor)
    full = cutout.solve(spec)
    reduced = cutout.solve(dict(spec, reduce_to_reference_planes=True))
    assert reduced["shield"]["removed_layers"] == ["B.Cu"]
    for key in ("free_edges", "tetrahedra"):
        assert reduced["mesh"][key] < full["mesh"][key]
    for key in ("s_real", "s_imag"):
        np.testing.assert_allclose(reduced[key], full[key], atol=1e-9, rtol=0)


def test_stitch_clamp_and_dual_counterbores(tmp_path):
    path = tmp_path/"stitch.kicad_pcb"
    path.write_text(Path("examples/stackup.kicad_pcb").read_text().rstrip()[:-1] +
                    '(via (at 14 9.55) (size .36) (drill .16) (layers "F.Cu" "B.Cu") (net 3)))')
    spec = json.loads(Path("examples/cutout.json").read_text())
    spec.update(board=str(path), near_layers=["In1.Cu","F.Cu"], far_layers=["In1.Cu","F.Cu"],
                mesh_mm=.5, frequency_hz=[2e9,4e9], port_mode="single",
                cells_per_ply=1, curve_tolerance_mm=.015)
    full = cutout.solve(spec)
    reduced = cutout.solve(dict(spec, reduce_to_reference_planes=True, clamp_reference_vias=True))
    assert reduced["shield"]["clamped_reference_vias"] == ["via1"]
    assert reduced["mesh"]["tetrahedra"] < full["mesh"]["tetrahedra"]
    for key in ("s_real", "s_imag"):
        np.testing.assert_allclose(full[key], reduced[key], atol=1e-8)
    drills = [dict(from_layer="F.Cu", stop_layer="In1.Cu", diameter_mm=.26, stub_mm=.035),
              dict(from_layer="B.Cu", stop_layer="In2.Cu", diameter_mm=.30, stub_mm=.08)]
    both = cutout.solve(dict(spec, via_padstacks={"via1": dict(backdrills=drills)}))
    assert both["via_geometry"][0]["tip_depths_mm"] == pytest.approx([.145, .38])
    for tip in [.145, .38]:
        assert np.isclose(both["mesh"]["z_planes_mm"], tip).any()


@pytest.mark.parametrize("original", [True, False])
def test_clamped_stitch_cannot_seal_plane_void(original):
    board, metal, spec = coupon()
    spec["clamp_reference_vias"] = True
    bore = sh.Point(1, 1).buffer(.1)
    via = SimpleNamespace(name="via1", net="GND", layers=board.layers, land_layers=board.layers,
                          pad_diameters_mm={}, bore=bore, backdrill=None)
    key = ("GND", "In2.Cu")
    for sheets in [board.copper, metal]:
        sheets[key] = sheets[key] - bore
    damaged = board.copper if original else metal
    damaged[key] = damaged[key] - sh.box(1.5, .5, 2, 1)
    _, _, _, audit = shield.reduce(board, metal, [(via, bore)], spec)
    assert audit["upper_plane"] == "In1.Cu"
    assert via.layers == board.layers
