"""Compact cooling, distributed heat terminals and external film maps."""
import csv
import math
import json
from pathlib import Path

import numpy as np
import pytest

from emlab import thermal, thermal_maps, workbench, solid, ipc
from emlab.thermal_links import Links, cooler
from tests.test_laminate import slab
import shapely as sh


def assembly():
    return json.loads(Path("examples/assembly_heat.json").read_text())


def test_parallel_package_paths(tmp_path):
    settings,e,d=slab(tmp_path)
    settings["heatsinks"]={"HS":dict(ambient_K_W=10)}
    settings["packages"]={"IC":dict(board_K_W=4,case_K_W=2,sink="HS",
                          tim=dict(area_mm2=10,conductivity_W_mK=5,thickness_mm=.1))}
    heat=thermal.CopperHeat(e[0],e[1],{},1.72e-8,settings,d)
    heat.converged(None,np.zeros(len(e[1])))
    t=heat.summary
    device=t["components"]["IC"]
    # Uniform full-plane source, series slab plus parallel case, TIM and cooler.
    board=4+(.001/.5+2*.000035/400+1/100)/1e-4
    sink=2+2+10
    rise=.1/(1/board+1/sink)
    assert device["junction_C"]==pytest.approx(20+rise,abs=1e-7)
    assert device["to_board_W"]==pytest.approx(rise/board)
    assert device["to_sink_W"]==pytest.approx(rise/sink)
    assert device["case_C"]==pytest.approx(20+rise-2*rise/sink)
    assert t["heatsinks"]["HS"]["temperature_C"]==pytest.approx(20+10*rise/sink)
    assert t["relative_heat_balance"]<1e-8


def test_map_upload_and_shared_sink(tmp_path):
    spec=assembly()
    files={k:Path(spec["thermal"][k]["file"]).read_text() for k in ("power_map","film_map")}
    result=workbench.study(dict(preset="assembly_heat",spec=spec,**files),workbench.presets(),tmp_path)
    out=tmp_path/result["id"]
    t=json.loads((out/"summary.json").read_text())["thermal"]
    assert t["footprints"]["U1"]["area_mm2"]==pytest.approx(24)
    assert t["footprints"]["U1"]["node_count"]>1
    assert t["components"]["U1"]["power_W"]==pytest.approx(1.2)
    assert t["cooling_zones"]["Back"]["area_mm2"]==pytest.approx(t["outer_area_mm2"]["bottom"])
    assert t["junction_peak_C"]>t["steady_peak_C"]
    assert t["components"]["U1"]["margin_C"]==pytest.approx(70-t["junction_peak_C"])
    assert sum(v["to_sink_W"] for v in t["components"].values())==pytest.approx(t["sink_heat_W"])
    assert t["energy"]["relative_error"]<1e-8 and t["energy"]["sink_J"]>0
    with (out/"thermal.csv").open() as stream:
        samples=list(csv.DictReader(stream))
    assert float(samples[-1]["junction_C U1"])==pytest.approx(t["junction_history_C"]["U1"][-1])
    with (out/"thermal_terminals.csv").open() as stream:
        weights=list(csv.DictReader(stream))
    assert sum(float(r["area_weight"]) for r in weights if r["name"]=="U2")==pytest.approx(1)
    assert all(0<=int(r["laminate_node_zero_based"])<t["thermal_nodes"] for r in weights)
    assert (out/"temperatures.html").exists() and (out/"components.csv").exists()


def test_local_air_temperature(tmp_path):
    settings,e,d=slab(tmp_path)
    # An isothermal bottom film environment 7 K above the global reference.
    d["offset"]=7*d["film"]
    heat=thermal.CopperHeat(e[0],e[1],{},1.72e-8,settings,d)
    heat.converged(None,np.zeros(len(e[1])))
    assert heat.temperature.min()==pytest.approx(27+.1/(100*1e-4))
    assert heat.summary["film_heat_W"]==pytest.approx(.1)


def test_map_validation(tmp_path):
    path=tmp_path/"zones.csv"
    first=Path("examples/board_films.csv").read_text().splitlines()
    def read(row):
        path.write_text("\n".join([*first[:2],row]))
        return thermal_maps.patches({"film_map":{"file":path}},sh.box(0,0,30,10),"film_map")
    with pytest.raises(ValueError,match="Overlapping"):
        read("Conflict,top,7,0,10,10,35,30")
    with pytest.raises(ValueError,match="Invalid"):
        read("Bad,top,10,0,12,1,NaN,30")
    with pytest.raises(ValueError,match="outside"):
        read("Bad,bottom,10,0,32,1,10,25")
    assert read("OK,bottom,0,0,8,10,20,30")[1][-1]==30


def test_unknown_sink():
    spec=assembly()["thermal"]
    spec["packages"]["U1"]["sink"]="missing"
    with pytest.raises(ValueError,match="known sink"):
        Links(spec,{"loads":{name:([0],np.ones(1),1.) for name in spec["packages"]}},1)


def test_coupled_dc_with_junction(tmp_path):
    spec=json.loads(Path("examples/laminate.json").read_text())
    ipc.solve(spec["board"],tmp_path)
    spec["board"]=str(tmp_path/"imported.kicad_pcb")
    spec["thermal"]["packages"]={"U2":dict(board_K_W=20,limit_C=30)}
    result=solid.solve(spec)
    t=result["thermal"]
    chip=t["components"]["U2"]
    assert chip["margin_C"]<0
    assert chip["junction_C"]-chip["mean_C"]==pytest.approx(.06*20)
    assert t["feedback"]["iterations"]>1
    assert t["total_heat_W"]==pytest.approx(.06+result["copper_loss_W"])


def test_fin_geometry_and_limit():
    fins=dict(width_mm=30,depth_mm=10,height_mm=10,thickness_mm=1,
              count=10,h_W_m2K=10,conductivity_W_mK=1e12)
    model=cooler(dict(plate_fins=fins))
    assert model["fin_efficiency"]==pytest.approx(1)
    assert model["effective_area_m2"]==pytest.approx((20*10+10*21*10)*1e-6)
    assert cooler(dict(plate_fins=dict(fins,conductivity_W_mK=2)))["fin_efficiency"]<.9
    with pytest.raises(ValueError,match="separated"):
        cooler(dict(plate_fins=dict(fins,count=30)))


def test_cold_plate_energy(tmp_path):
    spec=assembly()
    ipc.solve(spec["board"],tmp_path)
    spec["board"]=str(tmp_path/"imported.kicad_pcb")
    plate=dict(ua_W_K=.5,flow_kg_s=.001,specific_heat_J_kgK=4000,inlet_C=22)
    spec["thermal"]["heatsinks"]["HS1"]=dict(cold_plate=plate,capacity_J_K=2)
    t=solid.solve(spec)["thermal"]
    sink=t["heatsinks"]["HS1"]
    assert sink["rejected_W"]==pytest.approx(4*(sink["outlet_C"]-22))
    assert sink["conductance_W_K"]==pytest.approx(4*(1-math.exp(-.5/4)))
    assert t["film_heat_W"]+sink["rejected_W"]==pytest.approx(1.8)
    assert t["energy"]["relative_error"]<1e-7
