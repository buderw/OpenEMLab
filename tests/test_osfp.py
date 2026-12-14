import csv
import json
from pathlib import Path
import tempfile
import unittest
import numpy as np
from emlab import osfp, bankio, network


class Channel(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root=Path(tmp.name)
        self.out=self.root/"results"
        self.f=np.arange(1,6)*1e9
        self.order=list(range(1,33))
        self.s=np.zeros((5,32,32),complex)
        t=np.eye(16)*np.exp(-2j*np.pi*self.f[:,None,None]*25e-12)
        self.s[:,:16,16:]=self.s[:,16:,:16]=t
        self.model=self.source("model",self.s*.8)
        self.spec=dict(baud_GBd=6,sections=[dict(type="touchstone",**self.model)])

    def source(self,name,s):
        path=self.root/(name+".s32p")
        bankio.write(path,self.f,s,50)
        return dict(file=str(path),order=self.order.copy())

    def test_reference_and_port_reversal(self):
        ref=self.source("reference",self.s)
        ref["order"][16:18]=[18,17]
        result=osfp.solve(dict(self.spec,reference=ref),self.out)
        rows=result["lanes"]
        self.assertAlmostEqual(rows[0]["nyquist"]["delay_ps"],25)
        self.assertAlmostEqual(rows[0]["difference_nyquist"]["delta_IL_dB"],-20*np.log10(.8))
        self.assertAlmostEqual(abs(rows[0]["difference_nyquist"]["phase_error_deg"]),180)
        self.assertAlmostEqual(rows[1]["difference_nyquist"]["phase_error_deg"],0)
        self.assertTrue(any("P/N" in msg for msg in result["warnings"]))
        with (self.out/"ports.csv").open() as fp:
            self.assertEqual(list(csv.DictReader(fp))[48]["source_port"],"18")
        with (self.out/"comparison.csv").open() as fp:
            self.assertEqual(len(list(csv.DictReader(fp))),40)
        with self.assertRaisesRegex(ValueError,"previous"):
            osfp.solve(self.spec,self.out)

    def test_crosstalk_and_lane_exports(self):
        s=self.s*.5
        s[:,18:20,:2]=np.eye(2)*.03
        s[:,18:20,4:6]=np.eye(2)*.04
        s[:,2:4,:2]=np.eye(2)*.02
        self.spec["sections"].append(dict(type="touchstone",**self.source("conn",s)))
        r=osfp.solve(self.spec,self.out)
        victim=r["lanes"][1]["nyquist"]
        self.assertAlmostEqual(victim["PSFEXT_dB"],20*np.log10(.8*.05))
        self.assertAlmostEqual(victim["NEXT_dB"],20*np.log10(.8**2*.02))
        with (self.out/"crosstalk.csv").open() as fp:
            self.assertEqual(len(list(csv.DictReader(fp))),56*5)
        _,full,_=bankio.read(dict(file=self.out/"channel.s32p",order=self.order),None,50)
        for i,row in enumerate(r["lanes"]):
            _,lane,_=network.read(self.out/f"lane{i+1}.s4p")
            idx=np.array(row["ports"])-1
            np.testing.assert_allclose(lane,full[:,idx,:][:,:,idx],atol=1e-14)

    def test_independent_paths(self):
        paths=[dict(file=self.model["file"],order=[i,i+1,i+16,i+17]) for i in range(1,17,2)]
        spec=dict(baud_GBd=6,sections=[dict(type="independent",paths=paths)])
        r=osfp.solve(spec,self.out)
        self.assertTrue(any("excludes all inter-lane" in msg for msg in r["warnings"]))
        _,s,_=bankio.read(dict(file=self.out/"channel.s32p",order=self.order),None,50)
        np.testing.assert_allclose(s,self.s*.8)

    def test_uploads(self):
        from emlab.workbench import study
        def upload(source):
            return dict(name="bank.s32p",text=Path(source["file"]).read_text(),order=source["order"])
        Path("runs").mkdir(exist_ok=True)
        with tempfile.TemporaryDirectory(dir="runs") as tmp:
            spec=json.loads(Path("examples/osfp.json").read_text())
            spec.update(start_hz=1e9,stop_hz=5e9,points=5,mesh_check=False,baud_GBd=6)
            spec["sections"][0]["cells_per_height"]=4
            payload=dict(preset="osfp",spec=spec,conn=upload(self.model),ref=upload(self.source("ref",self.s)),
                         pcb=dict(name="x.kicad_pcb",text=Path("examples/eight.kicad_pcb").read_text()))
            job=study(payload,{"osfp":{"kind":"osfp"}},Path(tmp))
            self.assertIn("comparison.csv",job["files"])
            result=json.loads((Path(tmp)/job["id"]/"summary.json").read_text())
            self.assertFalse(result["synthetic_connector"])

    def test_demo(self):
        spec=json.loads(Path("examples/osfp.json").read_text())
        spec.update(points=3,baud_GBd=100)
        spec["sections"][0]["cells_per_height"]=8
        result=osfp.solve(spec,self.out)
        self.assertTrue(result["synthetic_connector"])
        self.assertGreater(result["mesh_max_IL_change_dB"],0)
        self.assertNotIn("nyquist",result["lanes"][0])
        self.assertIn("Synthetic connector placeholder",(self.out/"report.html").read_text(encoding="utf8"))
        self.assertIn("route_metadata",result["sections"][0]["details"])

    def test_reject_circular_or_unmapped_data(self):
        with self.assertRaisesRegex(ValueError,"independent"):
            osfp.solve(dict(self.spec,reference=self.model),self.out)
        self.spec["sections"][0]["order"]=[1]*32
        with self.assertRaisesRegex(ValueError,"unique"):
            osfp.solve(self.spec,self.out)
