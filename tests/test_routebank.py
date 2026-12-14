"""Geometry and port-order regressions for the synthetic eight-lane board."""
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from emlab.routebank import extract


BOARD = Path(__file__).resolve().parents[1] / "examples/eight.kicad_pcb"


class RouteBankTest(unittest.TestCase):
    def setUp(self):
        self.pairs = [[f"TX{i}_P", f"TX{i}_N"] for i in range(1, 9)]
        self.spec = dict(board=str(BOARD), reference_net="GND", nets=self.pairs)

    def edit(self, old, new):
        data = BOARD.read_text(encoding="utf8")
        self.assertIn(old, data)
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        board = Path(tmp.name) / "revised.kicad_pcb"
        board.write_text(data.replace(old, new), encoding="utf8")
        return dict(self.spec, board=str(board))

    def test_example(self):
        roughness = dict(model="hammerstad", rms_um=0.3)
        out = extract(dict(self.spec, lanes=8, trace_roughness=roughness, points=51))
        for name, value in dict(lanes=8, kind="microstrip", width_mm=.16, gap_mm=.18,
                                pair_gap_mm=.36, height_mm=.1, thickness_mm=.018,
                                length_mm=45., er=3.65, tan_delta=.008, points=51,
                                trace_roughness=roughness).items():
            self.assertEqual(out[name], value)
        meta = out["route_metadata"]
        self.assertEqual(meta["reference_layers"], ["B.Cu"])
        self.assertEqual(meta["warnings"], [])
        self.assertEqual(meta["nets"], self.pairs)
        self.assertEqual(meta["ports_xy_mm"], [
            [x, round(2.5 + lane * .86 + leg * .34, 2)]
            for x in (5, 50) for lane in range(8) for leg in (0, 1)])

    def test_bundle_ports(self):
        from emlab import bundle

        params = extract(dict(self.spec, cells_per_height=6, frequency_hz=[1e9, 10e9, 28e9]))
        out = bundle.solve(params)
        self.assertEqual(len(out["port_order"]), 32)
        self.assertEqual(out["port_order"][15:17], ["near8-", "far1+"])
        self.assertEqual(len(out["s_real"]), 3)
        self.assertEqual(len(out["s_real"][0]), 32)
        self.assertEqual(len(out["s_real"][0][0]), 32)

    def test_reversed_segment(self):
        spec = self.edit("(start 5 3.36) (end 50 3.36)", "(start 50 3.36) (end 5 3.36)")
        self.assertEqual(extract(spec)["route_metadata"]["ports_xy_mm"][2], [5, 3.36])

    def test_order(self):
        self.pairs[2].reverse()
        with self.assertRaisesRegex(ValueError, "order"):
            extract(self.spec)
        self.pairs[2].reverse()
        self.pairs[1], self.pairs[2] = self.pairs[2], self.pairs[1]
        with self.assertRaisesRegex(ValueError, "order"):
            extract(self.spec)

    def test_input(self):
        for change in (dict(nets=[self.pairs[0]]*8), dict(reference_net="TX3_N"),
                       dict(nets=["P", "N"]), dict(lanes=7), dict(pair_gap_mm=.3),
                       dict(width_mm=.2), dict(length_mm=50)):
            with self.subTest(change=change), self.assertRaises(ValueError):
                extract(dict(self.spec, **change))

    def test_geometry(self):
        for old, new, message in (
                ("(end 50 3.36)", "(end 49 3.36)", "aligned"),
                ("3.36)", "3.38)", "uniform"),
                ('"F.Cu") (net 3)', '"B.Cu") (net 3)', "Short|layer"),
                ('0.16) (layer "F.Cu") (net 3)', '0.17) (layer "F.Cu") (net 3)', "width"),
                ("(xy 54 11) (xy 1 11)", "(xy 54 9) (xy 1 9)", "reference")):
            with self.subTest(old=old), self.assertRaisesRegex(ValueError, message):
                extract(self.edit(old, new))

    def test_return_void_between_lanes(self):
        # A notch in the saved fill, between lanes 1 and 2 after the first mm.
        spec = self.edit("(xy 54 1) (xy 54 11)",
                         "(xy 54 1) (xy 54 3) (xy 6 3) (xy 6 3.2) (xy 54 3.2) (xy 54 11)")
        with self.assertRaisesRegex(ValueError, "reference"):
            extract(spec)
