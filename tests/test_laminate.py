"""Analytic slab, energy balance, topology and imported electrothermal workflows."""
import json
from pathlib import Path

import meshio
import numpy as np
import pytest

from emlab import ipc, laminate, solid, thermal
from emlab.board import Board
from emlab.__main__ import arguments, run


def slab(tmp_path):
    # Two separate full planes, 35 um metal on either side of a 1 mm dielectric.
    pcb=tmp_path/"slab.kicad_pcb"
    zones="".join(f'(zone (net {i}) (layer "{layer}") (filled_polygon (layer "{layer}") '
                  '(pts (xy 0 0)(xy 10 0)(xy 10 10)(xy 0 10)(xy 0 0))))'
                  for i,layer in enumerate(["F.Cu","B.Cu"],1))
    pcb.write_text('''(kicad_pcb (layers (0 "F.Cu" signal)(31 "B.Cu" signal))
    (setup (stackup (layer "F.Cu" (thickness 0.035))
    (layer "core" (thickness 1))(layer "B.Cu" (thickness 0.035))))
    (net 1 "TOP")(net 2 "BOTTOM")
    (gr_rect (start 0 0)(end 10 10)(layer "Edge.Cuts"))'''+zones+')')
    board=Board(dict(board=pcb)).build({"TOP","BOTTOM"})
    settings=dict(conductivity_W_mK=400,ambient_C=20,
                  laminate=dict(resin_W_mK=.3,gaps_W_mK=[.5],bottom_h_W_m2K=100),
                  sources=[dict(name="IC",side="top",bounds_mm=[0,0,10,10],power_W=.1)])
    pieces,_=solid._regions(board,{})
    electrical,d=laminate.build(board,pieces,{},2,"face",dict(thermal=settings))
    return settings,electrical,d


def test_exact_layered_slab(tmp_path):
    settings,e,d=slab(tmp_path)
    heat=thermal.CopperHeat(e[0],e[1],{},1.72e-8,settings,d)
    assert heat.converged(None,np.zeros(len(e[1])))
    # Through-plane series resistance plus a film on the bottom only.
    flux=.1/1e-4
    bottom=20+flux/100
    top=bottom+flux*(.001/.5+2*.000035/400)
    assert heat.temperature.min()==pytest.approx(bottom,abs=1e-6)
    assert heat.temperature.max()==pytest.approx(top,abs=1e-6)
    assert heat.summary["components"]["IC"]["mean_C"]==pytest.approx(top,abs=1e-6)
    assert heat.summary["film_heat_W"]==pytest.approx(.1)
    assert heat.summary["copper_heat_W"]==0


def test_transient_storage(tmp_path):
    settings,e,d=slab(tmp_path)
    settings["transient"]=dict(steps=20,dt_s=.1,volumetric_heat_capacity_J_m3K=3.45e6)
    settings["laminate"]["volumetric_heat_capacity_J_m3K"]=1.7e6
    heat=thermal.CopperHeat(e[0],e[1],{},1.72e-8,settings,d)
    heat.converged(None,np.zeros(len(e[1])))
    energy=heat.summary["energy"]
    assert energy["input_J"]==pytest.approx(.2)
    assert 0 < energy["stored_J"] < .2
    assert energy["relative_error"] < 1e-7
    assert 20 < heat.summary["end_peak_C"] < heat.summary["steady_peak_C"]


def test_imported_laminate(tmp_path):
    run(arguments(["solid","examples/laminate.json","-o",str(tmp_path)]))
    result=json.loads((tmp_path/"summary.json").read_text())
    h=result["thermal"]
    assert h["feedback"]["iterations"]>=2
    assert h["outer_area_mm2"]["top"]==pytest.approx(300-np.pi*(.5**2+2*.2**2),abs=.002)
    assert h["component_heat_W"]==pytest.approx(.06)
    assert h["anchor_heat_W"]+h["film_heat_W"]==pytest.approx(result["copper_loss_W"]+.06)
    assert 60<h["steady_peak_C"]<80
    board=meshio.read(tmp_path/"laminate.vtu")
    copper=meshio.read(tmp_path/"solid.vtu")
    assert len(board.points)>len(copper.points)
    assert board.point_data["steady_C"].max()==pytest.approx(h["steady_peak_C"])
    assert (tmp_path/"laminate.html").is_file()
    # Drills remain empty through every layer.
    centers=board.points[board.cells_dict["tetra"]].mean(axis=1)
    assert np.min(np.linalg.norm(centers[:,:2]-[6,5],axis=1))>.49


def test_pin_heat_and_invalid_inputs(tmp_path):
    spec=json.loads(Path("examples/laminate.json").read_text())
    ipc.solve(spec["board"],tmp_path)
    spec["board"]=str(tmp_path/"imported.kicad_pcb")
    t=spec["thermal"]
    t["sources"]=[dict(name="J2",pin="J2.1",power_W=.035)]
    with pytest.raises(ValueError,match="clamp"):
        solid.solve(spec)
    t["ambient_terminals"]=["J1.1","J1.2"]
    result=solid.solve(spec)
    assert result["thermal"]["components"]["J2"]["mean_C"]>25
    t["sources"]=[dict(name="hole",side="bottom",bounds_mm=[5,4,7,6],power_W=.1)]
    with pytest.raises(ValueError,match="intact"):
        solid.solve(spec)
    t["laminate"]["gaps_W_mK"]=[]
    with pytest.raises(ValueError,match="gaps_W_mK"):
        solid.solve(spec)
    del t["laminate"]
    with pytest.raises(ValueError,match="require a laminate"):
        solid.solve(spec)


def test_standalone_transient(tmp_path):
    run(arguments(["solid","examples/component_heat.json","-o",str(tmp_path)]))
    result=json.loads((tmp_path/"summary.json").read_text())
    t=result["thermal"]
    assert result["thermal_only"] and not (tmp_path/"solid.vtu").exists()
    assert t["component_heat_W"]==pytest.approx(.08)
    assert t["copper_heat_W"]==0
    assert t["energy"]["input_J"]==pytest.approx(4.8)
    assert t["energy"]["relative_error"]<1e-7
    assert len((tmp_path/"thermal.csv").read_text().splitlines())==122
    assert set(t["components"])=={"U2","J2"}


def test_no_silent_thermal_inputs():
    with pytest.raises(ValueError,match="electrical"):
        solid.solve(dict(thermal_only=True,loads=[]))
    with pytest.raises(ValueError,match="laminate"):
        solid.solve(dict(thermal_only=True,thermal=dict(sources=[{}])))
