"""3D copper validation, including drilled clearance, annular conductance and VTU fields."""
import json
import math
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import meshio
import numpy as np

from emlab.solid import solve


ROOT = Path(__file__).resolve().parents[1]


def fixture(name):
    data = json.loads((ROOT/f"examples/{name}.json").read_text(encoding="utf-8"))
    data["board"] = str(ROOT/data["board"])
    return data


class TestSolid(unittest.TestCase):
    def test_through_contact_reference(self):
        expected = json.loads((ROOT/"benchmarks/dc_loop.json").read_text())["expected"]
        data = fixture("board_loop")
        for pitch in (2, 1, .5):
            with self.subTest(pitch=pitch):
                r = solve(dict(data, mesh_mm=pitch, contact_mode="through"))
                for k,v in expected.items():
                    self.assertAlmostEqual(r[k], v, delta=v*1e-6)
                self.assertLess(max(r["checks"].values()),1e-6)
                self.assertEqual(r["mesh"]["conductor_components"],2)

    def test_face_electrode_and_contacts(self):
        data = dict(fixture("board_loop"), thickness_cells=2)
        through = solve(dict(data, contact_mode="through"))
        face = solve(data)
        self.assertGreater(face["drop_V"],through["drop_V"])
        loaded = solve(dict(data, contact_ohm={"J1.1":.001,"J2.2":.002}))
        self.assertAlmostEqual(loaded["drop_V"]-face["drop_V"], .015, delta=1e-7)
        self.assertAlmostEqual(loaded["loss_W"]-face["loss_W"], .075, delta=1e-6)

    def test_board_and_fields(self):
        data = fixture("solid_vias")
        data["mesh_mm"] = .5
        with TemporaryDirectory() as temp:
            path = Path(temp)
            r = solve(data, path)
            json.dumps(r, allow_nan=False)
            self.assertEqual(r["mesh"]["conductor_components"],3)
            self.assertEqual(r["mesh"]["layers"]["B.Cu"]["holes"],3)
            self.assertEqual(r["mesh"]["layers"]["F.Cu"]["conductors"],4)
            self.assertAlmostEqual(r["vias"]["via1"]["current_A"],5,delta=1e-5)
            self.assertAlmostEqual(r["vias"]["via2"]["current_A"],-5,delta=1e-5)
            self.assertLess(max(r["checks"].values()),1e-6)
            self.assertAlmostEqual(sum(i["loss_W"] for i in r["mesh"]["regions"]),r["loss_W"])
            mesh = meshio.read(path/"solid.vtu")
            tets = mesh.cells_dict["tetra"]
            self.assertEqual(len(tets),r["mesh"]["tetrahedra"])
            active = mesh.point_data["active"]
            self.assertTrue(np.any(active==0))
            self.assertTrue(np.all(mesh.cell_data["active"][0][:,None]==active[tets]))
            vertices = mesh.points[tets]
            det = np.linalg.det(vertices[:,1:]-vertices[:,:1])
            self.assertTrue((det>0).all())
            self.assertAlmostEqual(det.sum()/6,r["mesh"]["volume_mm3"])
            self.assertAlmostEqual(mesh.cell_data["loss_W"][0].sum(),r["copper_loss_W"])
            middle = vertices.mean(axis=1)
            for x in [25,95]:
                radius = np.hypot(middle[:,0]-x,middle[:,1]-10)
                self.assertGreater(radius.min(),.199)
            in_slot = (np.abs(middle[:,0]-60)<1.1)&(np.abs(middle[:,1]-10)<.399)
            self.assertFalse(in_slot.any())
            for name,i in r["mesh"]["terminal_ids"].items():
                values = mesh.point_data["voltage_V"][mesh.point_data["terminal_id"]==i]
                self.assertGreater(len(values),0)
                np.testing.assert_allclose(values,r["terminals"][name])

    def test_uniform_barrel_pair(self):
        # Tie each copper landing through the thickness. The dielectric-gap
        # solution on the two annular cylinders is linear in depth.
        text = ['(kicad_pcb (layers (0 "F.Cu" signal) (31 "B.Cu" signal))',
                '(net 1 "P") (net 2 "G")']
        for index,layer in enumerate(("F.Cu","B.Cu"),1):
            text.append(f'(footprint "connector" (layer "{layer}") (at 0 0) '
                        f'(property "Reference" "J{index}") '
                        f'(pad "1" smd circle (at 0 0) (size 1 1) (layers "{layer}") (net 1)) '
                        f'(pad "2" smd circle (at 2 0) (size 1 1) (layers "{layer}") (net 2)))')
        for index,x in enumerate((0,2),1):
            text.append(f'(via (at {x} 0) (size 1) (drill .4) (layers "F.Cu" "B.Cu") (net {index}))')
        with TemporaryDirectory() as temp:
            path = Path(temp)/"barrels.kicad_pcb"
            path.write_text(" ".join(text)+")",encoding="utf-8")
            d = dict(fixture("solid_vias"), board=str(path), contact_mode="through",
                     z_mm_by_layer={"F.Cu":0, "B.Cu":1.565},
                     thickness_mm_by_layer={"F.Cu":.035, "B.Cu":.035})
            r = solve(d)
            exact = 2*d["rho_ohm_m"]*1.53e-3/(math.pi*25e-6*425e-6)
            self.assertLess(abs(r["loop_ohm"]/exact - 1), .002)
            actual = sum(d["rho_ohm_m"]*1.53e-3/(region["volume_mm3"]/1.53*1e-6)
                         for region in r["mesh"]["regions"] if region["kind"]=="barrel")
            self.assertAlmostEqual(r["loop_ohm"],actual,delta=actual*1e-6)
            self.assertLess(max(r["checks"].values()),1e-6)

    def test_reject_impossible_solids(self):
        d = fixture("solid_vias")
        for changes in ({"plating_mm":1}, {"z_mm_by_layer":{"F.Cu":0,"B.Cu":0}},
                        {"contact_mode":"solder"}, {"barrel_cells":0}, {"thickness_cells":0}):
            with self.subTest(changes=changes), self.assertRaises(ValueError):
                solve({**d, **changes})
