"""Closed-form small-signal AC power model tests."""
import csv
import json
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from emlab.pdn import solve, sweep


ROOT = Path(__file__).resolve().parents[1]


def circuit(**branch):
    return {
        "start_hz": 1e4, "stop_hz": 1e8, "points": 101,
        "ports": [{"name": "A", "positive": "vdd", "negative": "vss"}],
        "branches": [{"name": "feed", "from": "vdd", "to": "vss", **branch}],
    }


class TestPDN(unittest.TestCase):
    def test_series_resonance(self):
        cap = 1e-6
        ind = 1 / ((2*np.pi*1e6)**2 * cap)
        data = circuit(r_ohm=0.01, l_h=ind, c_f=cap)
        f, z, checks = sweep(data)
        jw = 2j*np.pi*f
        np.testing.assert_allclose(z[:, 0, 0], 0.01+jw*ind+1/(jw*cap), atol=1e-14)
        self.assertEqual(float(f[np.argmin(np.abs(z[:, 0, 0]))]), 1e6)
        self.assertGreater(checks["minimum_hermitian_eigenvalue_ohm"], 0)
        self.assertAlmostEqual(solve(data)["driving"]["A"]["minimum_ohm"], 0.01)

    def test_ideal_series_resonance(self):
        data = circuit(l_h=1, c_f=1)
        data.update(start_hz=1/(2*np.pi), stop_hz=1)
        f, z, _ = sweep(data)
        self.assertAlmostEqual(abs(z[0, 0, 0]), 0)

    def test_shunt_bank(self):
        data = circuit(r_ohm=0.1)
        data["branches"].append({"name": "bank", "from": "vss", "to": "vdd",
                                 "c_f": 12e-6, "parallel": 4})
        f, z, _ = sweep(data)
        np.testing.assert_allclose(z[:, 0, 0], 1 / (10 + 2j*np.pi*f*48e-6))

    def test_transfer_impedance_and_polarity(self):
        data = circuit(r_ohm=0.1)
        data["branches"].extend([
            {"name": "p", "from": "vdd", "to": "p", "r_ohm": 0.05},
            {"name": "r", "from": "vss", "to": "r", "r_ohm": 0.02},
        ])
        data["ports"].append({"name": "B", "positive": "p", "negative": "r"})
        for sign in [1, -1]:
            _, z, checks = sweep(data)
            expected = [[0.1, 0.1*sign], [0.1*sign, 0.17]]
            np.testing.assert_allclose(z, np.broadcast_to(expected, z.shape), atol=1e-15)
            self.assertLess(checks["max_current_residual_A"], 1e-12)
            self.assertLess(checks["max_branch_residual_V"], 1e-12)
            data["ports"][1].update(positive="r", negative="p")

    def test_target_mask(self):
        data = circuit(r_ohm=0.05)
        data["target_ohm"] = 0.02
        check = solve(data)["driving"]["A"]
        self.assertFalse(check["sampled_pass"])
        self.assertAlmostEqual(check["margin_ohm"], -0.03)
        self.assertEqual(check["failing_sample_ranges"], [{"first_hz": 1e4, "last_hz": 1e8}])
        data["ports"][0]["target_ohm"] = 0.05
        self.assertTrue(solve(data)["driving"]["A"]["sampled_pass"])
        data["ports"][0]["target_ohm"]={"frequency_hz":[1e4,1e6,1e8],"ohm":[.08,.03,.09]}
        self.assertAlmostEqual(solve(data)["driving"]["A"]["margin_ohm"],-.02)
        data["ports"][0]["target_ohm"]["frequency_hz"][0]=2e4
        with self.assertRaisesRegex(ValueError,"cover"):
            solve(data)

    def test_example_low_frequency_and_export(self):
        data = json.loads((ROOT / "examples/pdn.json").read_text(encoding="utf-8"))
        data["start_hz"] = 1e-3
        _, z, _ = sweep(data)
        # At DC the decoupling capacitors open. Add both supply and return R.
        np.testing.assert_allclose(z[0].real, [[.0035, .0035], [.0035, .0045]], atol=1e-12)
        with TemporaryDirectory() as directory:
            path = Path(directory)
            summary = solve(data, path)
            json.dumps(summary, allow_nan=False)
            self.assertEqual(summary["warnings"], [])
            report = (path/"report.html").read_text(encoding="utf-8")
            self.assertIn("Power delivery impedance", report)
            with (path/"sweep.csv").open(newline="", encoding="utf-8") as fh:
                rows = list(csv.DictReader(fh))
            self.assertEqual(len(rows), data["points"])
            self.assertAlmostEqual(float(rows[0]["Z_1_2_real_ohm"]), 0.0035)

    def test_validation(self):
        for params in ({"r_ohm": -1}, {"l_h": float("inf")}, {"r_ohm": 0},
                       {"c_f": 1, "parallel": 0}, {"r_ohm": 1, "l_nh": 2}):
            with self.assertRaises(ValueError):
                solve(circuit(**params))
        data = circuit(r_ohm=0.01)
        data["branches"].append({"name": "island", "from": "x", "to": "y", "r_ohm": 0.1})
        with self.assertRaisesRegex(ValueError, "Disconnected"):
            solve(data)
        data = circuit(r_ohm=0.01)
        data["start_hz"] = 0
        with self.assertRaises(ValueError):
            solve(data)
