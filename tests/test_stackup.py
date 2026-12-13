"""Layer ordering, diagnostics and KiCad-to-solver stackup regression tests."""
import json
from pathlib import Path
import tempfile
import unittest

from emlab import pair, routes


ROOT = Path(__file__).resolve().parents[1]


def fixture(name="stackup"):
    study = json.loads((ROOT / f"examples/{name}.json").read_text(encoding="utf-8"))
    study["board"] = str(ROOT / study["board"])
    return study


class TestStackup(unittest.TestCase):
    def changed(self, replacements, name="stackup"):
        spec = fixture(name)
        board = Path(spec["board"]).read_text(encoding="utf-8")
        for before, after in replacements:
            self.assertIn(before,board)
            board = board.replace(before,after)
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        target = Path(tmp.name)/"changed.kicad_pcb"
        target.write_text(board, encoding="utf-8")
        spec["board"] = str(target)
        return spec

    def test_unequal_stripline(self):
        study = fixture()
        s = routes.extract(study)
        self.assertEqual([p["er"] for p in s["above_layers"]], [3.8,4.1])
        self.assertEqual([p["er"] for p in s["below_layers"]], [4.3,4.05])
        self.assertAlmostEqual(s["height_mm"], 0.12)
        self.assertAlmostEqual(s["top_height_mm"], 0.18)
        self.assertEqual(s["route_metadata"]["reference_layers"], ["In2.Cu","F.Cu"])
        self.assertNotIn("er",s)
        r = pair.solve(dict(s,points=11,cells_per_height=8))
        self.assertEqual([p["er"] for p in r["materials"]["layers_bottom_to_top"]],
                         [4.05,4.3,3.8,3.8,4.1])
        for key in ("trace_roughness","plane_roughness"):
            self.assertEqual(r["materials"][key], study[key])
        self.assertGreater(r["impedance_diff_ohm"], 90.)
        self.assertLess(r["impedance_diff_ohm"], 105.)
        json.dumps(r,allow_nan=False)
        del study["gap_material"]
        self.assertIn("gap_material",str(routes.extract(study)["route_metadata"]["warnings"]))

    def test_mask_opt_in(self):
        spec = fixture("stackup_mask")
        masked = routes.extract(spec)
        bare = routes.extract(dict(spec,include_mask=False))
        self.assertNotIn("above_layers",bare)
        self.assertIn("F.Mask",str(bare["route_metadata"]["warnings"]))
        self.assertAlmostEqual(masked["above_layers"][0]["thickness_mm"],0.015)
        mask_result = pair.solve(dict(masked,points=5,cells_per_height=8))
        bare_result = pair.solve(dict(bare,points=5,cells_per_height=8))
        self.assertIn("F.Mask",str(mask_result["warnings"]))
        self.assertGreater(mask_result["delay_diff_s"],bare_result["delay_diff_s"])
        self.assertLess(mask_result["impedance_diff_ohm"],bare_result["impedance_diff_ohm"])
        with self.assertRaisesRegex(ValueError,"include_mask"):
            routes.extract(dict(fixture("board_pair"),include_mask=True))
        with self.assertRaisesRegex(ValueError,"outer-layer"):
            routes.extract(dict(fixture(),include_mask=True))

    def test_bottom_side_order(self):
        study = self.changed([
            ('(39 "F.Mask" user)', '(38 "B.Mask" user)'),
            ('(layer "F.Mask"', '(layer "B.Mask"'),
            ('(width 0.22) (layer "F.Cu")','(width 0.22) (layer "B.Cu")'),
            ('(layer "B.Cu")','(layer "F.Cu")'),
            ('(width 0.22) (layer "F.Cu")','(width 0.22) (layer "B.Cu")'),
        ], "stackup_mask")
        s = routes.extract(study)
        self.assertEqual(s["route_metadata"]["layer"],"B.Cu")
        self.assertEqual([p["er"] for p in s["below_layers"]],[4.25,3.8])
        self.assertIn("B.Mask",s["above_layers"][0]["name"])

    def test_mixed_material_models_and_frequency(self):
        spec = self.changed([
            ("(epsilon_r 4.3)", "(epsilon_r 4.3) (spec_frequency 2200000000) (dielectric_model djordjevic_sarkar)"),
            ("(epsilon_r 4.05)", "(epsilon_r 4.05) (spec_frequency 1200000000) (dielectric_model constant)"),
        ])
        del spec["dielectric_model"],spec["reference_hz"]
        s = routes.extract(spec)
        near,far = s["below_layers"]
        self.assertEqual(near["dielectric_model"],"wideband")
        self.assertEqual(near["reference_hz"],2.2e9)
        self.assertEqual(far["dielectric_model"],"constant")
        self.assertNotIn("reference_hz",far)
        pair.solve(dict(s,points=5,cells_per_height=6))

    def test_material_override_leaves_mask_alone(self):
        spec = dict(fixture("stackup_mask"),er=4.0,tan_delta=0.02)
        section = routes.extract(spec)
        self.assertEqual([p["er"] for p in section["below_layers"]],[4.0,4.0])
        self.assertEqual(section["above_layers"][0]["er"],3.5)
        self.assertEqual(section["above_layers"][0]["tan_delta"],0.023)
        self.assertIn("er",section["route_metadata"]["overrides"])

    def test_invalid_plies(self):
        for original,replacement,error in (
            ("addsublayer","","duplicate"),
            ("(loss_tangent 0.010)","","loss tangent"),
            ("(thickness 0.055)","(thickness -1)","thickness"),
            ("(epsilon_r 3.8)","(epsilon_r 0.5)","er"),
        ):
            with self.subTest(original=original):
                with self.assertRaisesRegex(ValueError,error):
                    routes.extract(self.changed([(original,replacement)]))

    def test_excluded_nets_and_coplanar_reference(self):
        study = self.changed([
            ('(net 0 "")', '(net 0 "") (net 4 "Victim") '
             '(segment (start 10 9.5) (end 110 9.5) (width 0.1) (layer "In1.Cu") (net 3)) '
             '(segment (start 10 11.5) (end 110 11.5) (width 0.1) (layer "In1.Cu") (net 4))'),
        ])
        notices = str(routes.extract(study)["route_metadata"]["warnings"])
        self.assertIn("coplanar",notices)
        self.assertIn("1 other",notices)
