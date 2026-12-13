"""Synthetic PCB tests. Deliberately independent of a live KiCad installation."""
import json
import math
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from emlab import board, pair, routes

ROOT = Path(__file__).resolve().parents[1]


def _case(name):
    study = json.loads((ROOT / f"examples/board_{name}.json").read_text(encoding="utf-8"))
    study["board"] = str(ROOT / study["board"])
    return study


class BoardTest(unittest.TestCase):
    def edit(self, name, replacements):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        spec = _case(name)
        data = Path(spec["board"]).read_text(encoding="utf-8")
        for before, after in replacements:
            self.assertIn(before, data)
            data = data.replace(before, after)
        target = Path(temp.name) / "revised.kicad_pcb"
        target.write_text(data, encoding="utf-8")
        spec["board"] = str(target)
        return spec

    def test_import_strip_with_rotated_connector(self):
        expected = json.loads((ROOT / "benchmarks/dc_loop.json").read_text(encoding="utf-8"))["expected"]
        for pitch in (2., 1., 0.5):
            with self.subTest(pitch=pitch):
                r = board.solve(dict(_case("loop"), mesh_mm=pitch))
                json.dumps(r, allow_nan=False)
                self.assertEqual(r["board"]["layers"], ["F.Cu","B.Cu"])
                self.assertEqual(r["warnings"], [])
                self.assertEqual(r["mesh"]["sheets"]["F.Cu GND"]["islands"], 1)
                self.assertEqual(r["mesh"]["sheets"]["F.Cu VDD"]["thickness_mm"], 0.035)
                for key, value in expected.items():
                    self.assertAlmostEqual(r[key], value, delta=1e-7*abs(value))

    def test_vias_slot_island_and_convergence(self):
        study = _case("vias")
        losses = []
        for pitch in (0.5, 0.25, 0.125):
            r = board.solve(dict(study, mesh_mm=pitch, fields=True))
            losses.append(r["loss_W"])
            self.assertTrue(any("unpowered" in text for text in r["warnings"]))
            self.assertIn(None,r["fields"]["node_V"])
            self.assertEqual(r["mesh"]["sheets"]["F.Cu VDD"]["islands"], 3)
            bot = r["mesh"]["sheets"]["B.Cu VDD"]
            area = 70*2 + math.pi - 2*math.pi*0.2**2 - 2.2*0.8 - math.pi*0.4**2
            self.assertAlmostEqual(bot["copper_mm2"],area,delta=0.01)
            self.assertEqual(r["board"]["barrels"][0]["xy_mm"], [25.,10.])
            self.assertAlmostEqual(r["board"]["barrels"][0]["depth_mm"], 1.565)
            self.assertAlmostEqual(r["vias"]["via1"]["current_A"],5.,places=6)
            self.assertAlmostEqual(r["vias"]["via2"]["current_A"],-5.,places=6)
            self.assertLess(max(r["checks"].values()),1e-6)
        self.assertLess(abs(losses[-1]/losses[-2]-1),0.003)

    def test_incomplete_stack_fails_without_overrides(self):
        spec = self.edit("vias",[("(thickness 1.53)", "")])
        with self.assertRaisesRegex(ValueError,"z_mm_by_layer"):
            board.solve(spec)
        spec["z_mm_by_layer"] = {"F.Cu":0., "B.Cu":1.565}
        self.assertIn("via1",board.solve(spec)["vias"])
        del spec["plating_mm"]
        with self.assertRaisesRegex(ValueError,"plating_mm"):
            board.solve(spec)

    def test_connectivity_from_geometry(self):
        broken = self.edit("loop", [("(end 111 14)", "(end 107 14)")])
        with self.assertRaisesRegex(ValueError,"open"):
            board.solve(broken)
        short = self.edit("loop", [("(end 111 14)", "(end 111 10)")])
        with self.assertRaisesRegex(ValueError,"Short"):
            board.solve(short)

    def test_mesh_guard(self):
        with self.assertRaisesRegex(ValueError,"mesh"):
            board.solve(dict(_case("loop"),mesh_mm=0.001))

    def test_microstrip_to_four_port(self):
        spec = routes.extract(_case("pair"))
        json.dumps(spec,allow_nan=False)
        self.assertEqual(spec["kind"], "microstrip")
        self.assertEqual(spec["width_mm"],0.22)
        self.assertEqual(spec["length_mm"],100.)
        self.assertEqual(spec["er"],4.05)
        self.assertEqual(spec["tan_delta"],0.014)
        self.assertAlmostEqual(spec["gap_mm"],0.20)
        self.assertEqual(spec["route_metadata"]["ports_xy_mm"],
                         [[10.,10.],[10.,10.42],[110.,10.],[110.,10.42]])
        result = pair.solve(dict(spec,points=11,cells_per_height=8))
        self.assertEqual(len(result["s_real"]),11)
        self.assertEqual(len(result["s_real"][0]),4)
        self.assertGreater(result["delay_diff_s"],100e-3/299792458)

    def test_route_rejects_unsupported_geometry(self):
        for before, after, message in (
            ("(end 10 10.42)", "(end 11 10.42)", "parallel"),
            ("(end 60 10)", "(end 60 10.05)", "collinear"),
            ("(xy 114 14)", "(xy 114 10.6)", "reference"),
            ("(filled_polygon ", "(absent_polygon ", "Missing filled"),
            ("(loss_tangent 0.014)", "", "loss tangent"),
        ):
            with self.subTest(before=before):
                with self.assertRaisesRegex(ValueError,message):
                    routes.extract(self.edit("pair",[(before,after)]))

    def test_stripline_two_references(self):
        spec = self.edit("pair", [
            ('(31 "B.Cu" signal)', '(1 "In1.Cu" signal) (31 "B.Cu" signal)'),
            ('(layer "B.Cu" (type "copper")',
             '(layer "In1.Cu" (type "copper") (thickness 0.018)) '
             '(layer "dielectric 2" (type "core") (thickness 0.2) (epsilon_r 4.05) (loss_tangent 0.014)) '
             '(layer "B.Cu" (type "copper")'),
            ('(width 0.22) (layer "F.Cu")', '(width 0.22) (layer "In1.Cu")'),
            ('(zone (net 3)', '(zone (net 3) (layer "F.Cu") (filled_polygon (layer "F.Cu") '
             '(pts (xy 6 6) (xy 114 6) (xy 114 14) (xy 6 14)))) (zone (net 3)'),
        ])
        r = routes.extract(spec)
        self.assertEqual(r["kind"],"stripline")
        self.assertEqual(r["top_height_mm"],0.15)
        self.assertEqual(r["height_mm"],0.2)
        self.assertEqual(r["thickness_mm"],0.018)
