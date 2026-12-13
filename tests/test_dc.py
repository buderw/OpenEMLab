"""Physical acceptance and failure cases for the sheet DC solver."""
import json
import math
import unittest
from copy import deepcopy
from pathlib import Path

from emlab.dc import loop_spec, solve, solve_mesh


ROOT = Path(__file__).resolve().parents[1]
LOOP = json.loads((ROOT / "benchmarks/dc_loop.json").read_text(encoding="utf-8"))
VIA_CASE = json.loads((ROOT / "examples/dc_vias.json").read_text(encoding="utf-8"))


class TestDC(unittest.TestCase):
    def test_strip_refinement(self):
        for cells in ([1, 1], [25, 2], [100, 8]):
            with self.subTest(cells=cells):
                result = solve({**LOOP["input"], "cells": cells})
                self.assertEqual(result["warnings"], [])
                for key, expected in LOOP["expected"].items():
                    self.assertAlmostEqual(result[key], expected, delta=expected * 1e-7)
                self.assertLess(max(result["checks"].values()), 1e-6)
                self.assertEqual(result["mesh"]["triangles"], 4 * cells[0] * cells[1])
                self.assertAlmostEqual(result["source"]["current_A"], 5, places=6)
                self.assertAlmostEqual(result["source"]["return_A"], 5, places=6)
                json.dumps(result, allow_nan=False)

    def test_benchmark_does_not_consult_expected(self):
        result = solve({**LOOP, "expected": {"load_V": 420}})
        self.assertAlmostEqual(result["load_V"], 0.7537142857)

    def test_signed_fields(self):
        data = {**LOOP["input"], "fields": True, "cells": [8, 3]}
        r = solve(data)
        fields = r["fields"]
        self.assertAlmostEqual(sum(fields["element_loss_W"]), r["loss_W"])
        for index, (jx, jy) in enumerate(fields["J_A_per_m2"]):
            sign = 1 if index < 48 else -1
            self.assertAlmostEqual(jx, sign * 5 / (2e-3 * 35e-6), delta=0.01)
            self.assertAlmostEqual(jy, 0, delta=0.01)
        self.assertEqual(len(fields["node_V"]), 72)
        json.dumps(r, allow_nan=False)

    def test_unequal_parallel_paths_with_contacts_and_via_pair(self):
        r = solve(VIA_CASE)
        rho = VIA_CASE["rho_ohm_m"]
        direct = rho * 0.05 / (0.002 * 35e-6)
        via = rho * 0.0004 / (math.pi * ((145e-6)**2 - (125e-6)**2))
        alternate = 2*direct + 2*via
        expected = 1/(1/direct + 1/alternate) + 0.4*direct + 0.003
        self.assertAlmostEqual(r["loop_ohm"], expected, places=9)
        self.assertAlmostEqual(r["loss_W"], 25 * expected, places=8)
        for v in r["vias"].values():
            self.assertAlmostEqual(v["resistance_ohm"], via, places=12)
            self.assertAlmostEqual(v["current_A"], 5 * direct / (direct + alternate))
        self.assertAlmostEqual(r["contacts"]["vin"]["current_A"], 5)
        self.assertAlmostEqual(r["contacts"]["gnd"]["current_A"], -5)
        self.assertLess(max(r["checks"].values()), 1e-6)

    def test_multiple_loads_shared_source(self):
        spec = loop_spec(LOOP["input"])
        spec["loads"].append({"name": "extra", "positive": "vdd", "negative": "vss", "current_A": 2})
        r = solve(spec)
        self.assertNotIn("loop_ohm", r)
        self.assertAlmostEqual(r["source"]["current_A"], 7)
        self.assertAlmostEqual(r["loads"]["extra"]["drop_V"], LOOP["expected"]["loop_ohm"] * 7)

    def test_arbitrary_mesh_patch_test(self):
        # Rectangle with an off-centre vertex, obtuse triangles and mixed winding.
        xy = [(0, 0), (2, 0), (2, 1), (0, 1), (0.2, 0.4)] * 2
        tris = [(0, 1, 4, 1), (2, 1, 4, 1), (2, 3, 4, 1), (0, 3, 4, 1)]
        tris += [(i+5, j+5, k+5, t) for i, j, k, t in tris]
        terms = {"vin": [0, 3], "vdd": [1, 2], "gnd": [5, 8], "vss": [6, 7]}
        spec = loop_spec(LOOP["input"])
        spec.update(fields=True, rho_ohm_m=0.01)
        result = solve_mesh(xy, tris, [], terms, spec)
        self.assertAlmostEqual(result["loop_ohm"], 0.04)
        self.assertAlmostEqual(result["fields"]["node_V"][4], 0.99)
        self.assertAlmostEqual(result["fields"]["node_V"][9], 0.01)

    def test_passive_island(self):
        spec = loop_spec(LOOP["input"])
        spec["sheets"].append(dict(spec["sheets"][0], name="island", contacts={"left": "probe"}))
        spec["fields"] = True
        r = solve(spec)
        self.assertIn("Ignored 1", r["warnings"][0])
        self.assertIsNone(r["terminals"]["probe"])
        self.assertIsNone(r["fields"]["node_V"][-1])
        self.assertIsNone(r["fields"]["J_A_per_m2"][-1])
        self.assertAlmostEqual(r["load_V"], LOOP["expected"]["load_V"])

    def test_disconnected_return(self):
        spec = loop_spec(LOOP["input"])
        spec["sheets"][1]["contacts"].pop("right")
        spec["sheets"].append(dict(spec["sheets"][1], name="disconnected", contacts={"right": "vss"}))
        with self.assertRaisesRegex(ValueError, "open or reversed"):
            solve(spec)

    def test_short(self):
        spec = loop_spec(LOOP["input"])
        spec["vias"] = [{"name": "short", "from": "vin", "to": "gnd", "resistance_ohm": 0.1}]
        with self.assertRaisesRegex(ValueError, "DC short"):
            solve(spec)

    def test_bad_mesh_and_contact(self):
        spec = loop_spec(LOOP["input"])
        spec["sheets"][1]["contacts"]["top"] = "oops"
        with self.assertRaisesRegex(ValueError, "Overlapping"):
            solve(spec)
        with self.assertRaisesRegex(ValueError, "Degenerate"):
            solve_mesh([(0, 0), (1, 0), (2, 0)], [(0, 1, 2, 1)], [], {}, spec)
        with self.assertRaisesRegex(ValueError, "positive"):
            solve({**LOOP["input"], "rho_ohm_m": -1})

    def test_via_resistance_override(self):
        spec = deepcopy(VIA_CASE)
        spec["vias"][0]["resistance_ohm"] = 0.1
        with self.assertRaisesRegex(ValueError, "both"):
            solve(spec)
        spec["vias"][0] = {"name": "V1", "from": "vin", "to": "aux_in", "resistance_ohm": 0.1}
        self.assertAlmostEqual(solve(spec)["vias"]["V1"]["resistance_ohm"], 0.1)

    def test_offline_report(self):
        from tempfile import TemporaryDirectory
        from emlab.dc_view import render

        data = {**LOOP, "fields": True}
        result = solve(data)
        result["warnings"].append("</script><script>unsafe()")
        with TemporaryDirectory() as directory:
            path = Path(directory) / "report.html"
            render(result, path)
            html = path.read_text(encoding="utf-8")
            self.assertEqual(html.count("</script>"), 2)
            payload = html.split('id="study">')[1].split('</script>')[0]
            self.assertEqual(json.loads(payload), result)
            self.assertNotIn("<script src", html)
            with self.assertRaisesRegex(ValueError, "Enable fields"):
                render(solve(LOOP), path)
