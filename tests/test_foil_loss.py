"""Synthetic rectangular foil and lossless stripline checks."""
import json
from pathlib import Path

import numpy as np
import pytest
from skfem import MeshTet

from emlab import cutout
from emlab.foil_loss import foil_surfaces


def test_foil_area_and_barrel_contacts():
    mesh = MeshTet.init_tensor(*[np.arange(4) * v for v in (.002, .003, .0001)])
    centers = mesh.p[:, mesh.t].mean(axis=1)
    tags = 1 * np.all((centers > np.array([.002, .003, .0001])[:, None]) &
                      (centers < np.array([.004, .006, .0002])[:, None]), axis=0)
    groups = dict(foil_cells=tags, barrel=[])
    args = groups, mesh, [2e9], 1.724e-8
    surfaces, _ = foil_surfaces({}, *args)
    for face, expected in (("top", 6e-6), ("bottom", 6e-6), ("edge", 1e-6)):
        cells, normals, area, _ = surfaces["plane_" + face]
        assert area.sum() == pytest.approx(expected)
        assert not tags[cells].any()
        np.testing.assert_allclose(normals[:, 2], {"top": -1, "bottom": 1, "edge": 0}[face])
    # A 3 mm x 0.3 mm vertical sheet has two sides, except for its central
    # 3 mm x 0.1 mm land, which replaces a foil wall and has one field side.
    x, y, _ = mesh.p[:, mesh.facets]
    groups["barrel"] = np.flatnonzero(np.all((x == .002) & (y >= .003) & (y <= .006), axis=0))
    surfaces, _ = foil_surfaces({}, *args)
    assert surfaces["plane_edge"][2].sum() == pytest.approx(.7e-6)
    assert surfaces["barrel"][2].sum() == pytest.approx(1.5e-6)
    assert not tags[surfaces["barrel"][0]].any()
    with pytest.raises(ValueError, match="face_roughness"):
        foil_surfaces({"face_roughness": {"trace_side": {}}}, *args)


def test_stripline_first_order_power():
    spec = json.loads(Path("examples/port_control.json").read_text())
    spec.update(cells_per_ply=1, finite_foil=True, edge_refinement_mm=[.075],
                frequency_hz=[2e9, 6e9], foil_fill={"In1.Cu": {"er": 4.1, "tan_delta": 0}})
    pec = cutout.solve(spec)
    spec.update(conductor="perturbation")
    smooth = cutout.solve(spec)
    rough = cutout.solve(dict(spec, face_roughness={
        "trace_edge": {"model": "hammerstad", "rms_um": 2}}))
    for part in ("real", "imag"):
        np.testing.assert_allclose(rough["smooth_" + part], smooth["s_" + part], atol=1e-12)
    for base, changed in zip(smooth["loss_fractions"], rough["loss_fractions"]):
        assert changed["trace_edge"] > base["trace_edge"] > 0
        for key in ("trace_top", "trace_bottom", "plane_top", "plane_bottom"):
            assert changed[key] == pytest.approx(base[key]) and base[key] > 0

    def reflected(result):
        s = np.asarray(result["s_real"]) + 1j * np.asarray(result["s_imag"])
        return (s[:, :, 0] - s[:, :, 1]) / np.sqrt(2)

    b = reflected(pec)
    for result in (smooth, rough):
        removed = -2 * np.sum(b.conj() * (reflected(result) - b), axis=1).real
        expected = [sum(row.values()) for row in result["loss_fractions"]]
        np.testing.assert_allclose(removed, expected, rtol=1e-6)
