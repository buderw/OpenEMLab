"""Regression tests for physical lane lengths, strobe skew and timing handoff."""
import json
import math
from pathlib import Path
import tempfile
import unittest

from emlab import audit, timing

ROOT = Path(__file__).resolve().parents[1]


class AuditTest(unittest.TestCase):
    def setUp(self):
        self.spec = json.loads((ROOT / "examples/audit.json").read_text(encoding="utf-8"))
        self.spec["board"] = str(ROOT / self.spec["board"])
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.out = Path(tmp.name)

    def test_path_lengths_and_skew(self):
        r = audit.solve(self.spec)
        json.dumps(r, allow_nan=False)
        self.assertAlmostEqual(r["paths"]["DQ4"]["length_mm"], 98 + 2*math.sqrt(2))
        self.assertAlmostEqual(r["paths"]["DQ5"]["length_mm"], 98 + math.pi)
        self.assertAlmostEqual(r["paths"]["DQ7"]["via_mm"], 3.13)
        self.assertEqual(r["paths"]["DQ7"]["layer_lengths_mm"], {"F.Cu":54.,"B.Cu":50.})
        self.assertAlmostEqual(r["strobe_p_minus_n_ps"], -2.)
        self.assertAlmostEqual(r["strobe_delay_ps"], 602.)
        self.assertAlmostEqual(r["max_abs_data_skew_ps"], 86.171)
        self.assertEqual(r["worst_data_net"], "DQ7")
        self.assertAlmostEqual(r["ui_ps"], 156.25)
        self.assertTrue(r["strobe_within_budget"])
        self.assertFalse(r["data_within_budget"])

    def test_handoff(self):
        r = audit.solve(self.spec, self.out)
        self.assertIn("DQ7", (self.out/"report.html").read_text(encoding="utf-8"))
        study = json.loads((self.out/"timing.json").read_text(encoding="utf-8"))
        result,_ = timing.evaluate(study)
        self.assertFalse(result["within_budget"])
        for n,row in result["data"].items():
            self.assertAlmostEqual(row["skew_ps"],r["paths"][n]["skew_ps"],delta=0.01)

    def test_missing_delay_inputs(self):
        del self.spec["via_ps_per_mm"]
        with self.assertRaisesRegex(ValueError,"via_ps_per_mm"):
            audit.solve(self.spec)
        del self.spec["ps_per_mm_by_layer"]["F.Cu"]
        with self.assertRaisesRegex(ValueError,"F.Cu"):
            audit.solve(self.spec)

    def test_broken_graph(self):
        data = Path(self.spec["board"]).read_text(encoding="utf-8")
        board = self.out/"bad.kicad_pcb"
        self.spec["board"] = str(board)
        for old,new in (("(start 60 31)","(start 59 31)"), ("(end 35 43)","(end 34 43)")):
            board.write_text(data.replace(old,new),encoding="utf-8")
            with self.assertRaisesRegex(ValueError,"DQ[47]"):
                audit.solve(self.spec)
