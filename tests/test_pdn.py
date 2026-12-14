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

class TestDecaps(unittest.TestCase):
    def test_selection_and_replay(self):
        data = json.loads((ROOT/"examples/decaps.json").read_text())
        original = json.dumps(data)
        with TemporaryDirectory() as tmp:
            result = solve(data, tmp)
            report = (Path(tmp)/"report.html").read_text(encoding="utf-8")
            self.assertIn("Before selection", report)
            self.assertIn("PKG1", report)
            with (Path(tmp)/"populations.csv").open() as stream:
                candidates=list(csv.DictReader(stream))
            self.assertEqual(len(candidates),125)
            self.assertEqual(min(int(c["cost_cents"]) for c in candidates if c["sampled_pass"]=="True"),8)
            with (Path(tmp)/"sweep.csv").open() as stream:
                rows = list(csv.DictReader(stream))
        self.assertEqual(json.dumps(data), original)
        search = result["decap_search"]
        self.assertEqual((search["evaluated"],search["passing"]), (125,21))
        self.assertEqual(search["cost_cents"], 8)
        self.assertEqual(search["count"], 2)
        self.assertEqual([(c["site"],c["part"]) for c in search["selected"]],
                         [("C1","4u7"),("PKG1","100n")])
        self.assertTrue(all(v["sampled_pass"] for v in result["driving"].values()))
        self.assertGreater(search["baseline_ratio"],15)
        self.assertAlmostEqual(search["worst_ratio"],.856791842,places=7)
        self.assertAlmostEqual(search["selected"][0]["branch"]["l_h"]*1e12,300)
        del data["decap_search"]
        data["branches"].extend(c["branch"] for c in search["selected"])
        self.assertEqual(solve(data)["driving"],result["driving"])
        _, z, _ = sweep(data)
        np.testing.assert_allclose([float(row["Z_2_1_real_ohm"]) for row in rows],z[:,1,0].real)

    def simple(self):
        data = circuit(r_ohm=.1)
        data.update(start_hz=1e6,stop_hz=2e6,points=5,target_ohm=.02)
        data["decap_search"]=dict(max_count=1,budget_cents=4,
            sites=[{"name":"A1","from":"vdd","to":"vss","mount_r_ohm":.001},
                   {"name":"A2","from":"vdd","to":"vss","parts":["better"]}],
            parts=[dict(name="cheap",cost_cents=2,c_f=100e-6,r_ohm=.015),
                   dict(name="better",cost_cents=4,c_f=100e-6,r_ohm=.005)])
        return data

    def test_cost_and_limits(self):
        data = self.simple()
        cfg = data["decap_search"]
        s = solve(data)["decap_search"]
        self.assertEqual(s["evaluated"],4)
        self.assertEqual(s["passing"],3)
        self.assertEqual(s["selected"][0]["part"],"cheap")
        data["target_ohm"] = .001
        r = solve(data)
        s = r["decap_search"]
        self.assertEqual(s["passing"],0)
        self.assertFalse(s["sampled_pass"])
        self.assertIn("No legal",r["warnings"][0])
        self.assertEqual(s["selected"][0]["site"],"A2")
        cfg["budget_cents"] = 2
        self.assertEqual(solve(data)["decap_search"]["evaluated"],2)
        cfg.update(max_count=0,budget_cents=10)
        self.assertEqual(solve(data)["decap_search"]["evaluated"],1)
        cfg.update(max_count=2)
        self.assertEqual(solve(data)["decap_search"]["count"],2)
        data["target_ohm"]=.2
        self.assertEqual(solve(data)["decap_search"]["selected"],[])

    def test_bad_search(self):
        data = self.simple()
        cfg = data["decap_search"]
        for key, value in [("max_count",True),("budget_cents",3.5),("parts",[]),("sites",[])]:
            with self.assertRaises(ValueError):
                solve(dict(data,decap_search={**cfg,key:value}))
        for changes in [{"from":"missing"},{"parts":["unknown"]},{"mount_l_h":-1},{"name":"feed"}]:
            with self.assertRaises(ValueError):
                solve(dict(data,decap_search=dict(cfg,sites=[{**cfg["sites"][0],**changes}])))
        cfg.update(sites=[dict(cfg["sites"][0],name=str(i)) for i in range(10)],
                   max_count=10,budget_cents=40)
        with self.assertRaisesRegex(ValueError,"too large"):
            solve(data)
        del data["target_ohm"]
        with self.assertRaisesRegex(ValueError,"target"):
            solve(data)
