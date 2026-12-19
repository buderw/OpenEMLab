"""Analytic limits, round trips and inter-study consistency."""
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pytest

from emlab import (airflow,burst,compare,diegrid,gerber,ipc,odb,port_refine,
                   powergrid,serial,workbench)


def example(name):
    return json.loads(Path(f"examples/{name}.json").read_text())


def test_port_edges_and_cross_checks(tmp_path):
    s = example("edgecheck")
    r = compare.solve(s,tmp_path)
    ref = r["refinement"]
    assert ref["stable_both"] and len(ref["cross_checks"])==2
    assert len(ref["wave_steps"])>=3
    assert not ref["wave_steps"][0]["within_targets"]
    assert all(x["within_targets"] for x in ref["cross_checks"])
    assert len({r["inputs"][k]["mesh"]["free_edges"] for k in ["Cross 0","Cross 1","Grid 2"]})==3


def test_conforming_local_split():
    x,y = np.meshgrid(np.arange(12.),np.arange(10.))
    pts = np.c_[x.ravel(),y.ravel()]
    a = np.arange(len(pts)).reshape(x.shape)[:-1,:-1].ravel()
    tri = np.vstack([np.c_[a,a+1,a+12],np.c_[a+1,a+13,a+12]])
    er = np.where(pts[tri,0].mean(axis=1)<6,2.,4.)
    walls = np.array([[52,53],[53,54]])
    p,t,w,v,e = port_refine._local(pts,tri,walls,pts,er)
    assert len(tri)<len(t)<4*len(tri)
    np.testing.assert_allclose(p,v)
    assert len(w)==4
    q = p[t]
    area = np.linalg.det(q[:,1:]-q[:,:1])/2
    assert area.min()>0
    assert area[e==2].sum()==pytest.approx(54)
    assert area[e==4].sum()==pytest.approx(45)
    edges = np.sort(np.vstack([t[:,[0,1]],t[:,[1,2]],t[:,[2,0]]]),axis=1)
    pairs,counts = np.unique(edges,axis=0,return_counts=True)
    assert max(counts)==2
    for u,v in p[pairs[counts==1]]:
        assert (u[0]==v[0] and u[0] in (0,11)) or (u[1]==v[1] and u[1] in (0,9))


def test_slit_balance_and_free_convection(tmp_path):
    s = example("airflow")
    r = airflow.solve(s,tmp_path)
    assert r["max_mass_residual_kg_s"]<1e-12
    assert abs(r["balance_error_W"])<1e-9
    assert any(abs(f["start"]-f["end"])==12 and f["start"]>=0 and
               f["end"]>=0 and abs(f["flow_g_s"])>1e-8 for f in r["faces"])
    s.update(cells=[1,1],vertical=False,restrictions=[],heaters=[dict(name="U",cell=[0,0],W=.01)])
    r = airflow.solve(s)
    expected = 1.2*1000*.003**3*3/(12*1.82e-5)
    assert r["mass_flow_g_s"]==pytest.approx(expected)
    assert r["source_C"]["U"]==pytest.approx(22+.01/(expected*.001*1005)+.01/(35*.015**2))
    s.update(vertical=True,pressure_Pa=0)
    natural = airflow.solve(s)
    assert natural["iterations"]>1 and natural["mass_flow_g_s"]>0
    assert abs(natural["balance_error_W"])<1e-9
    assert natural["source_C"]["U"]>r["source_C"]["U"]


def test_board_feedback_and_pin_map(tmp_path):
    s = example("boardheat")
    hot = powergrid.solve(s,tmp_path)
    s.pop("cooling")
    cold = powergrid.solve(s)
    assert hot["board_imports"]["B"]["file"]=="examples/ipc_vias.xml"
    assert hot["iteration_history"][-1]["error_C"]<1e-5
    assert [v["current_A"] for v in hot["loads"]]==[1,2]
    assert hot["loads"][1]["voltage_V"]<cold["loads"][1]["voltage_V"]
    assert hot["assembly_loss_W"]==pytest.approx(sum(m["loss_W"] for m in hot["models"].values())+.008)
    assert all(abs(sum(m["terminal_A"]))<1e-8 for m in hot["models"].values())
    s["cell_map"]["pins"]["Other"]=[]
    with pytest.raises(ValueError,match="Missing current"):
        powergrid.solve(s)


def test_diegrid_backward_euler(tmp_path):
    s = example("diegrid")
    s.update(cells=[1,1],supply_V=1,cell_pF=100,time_ps=[0,10,30],
             bumps=[dict(rail=k,cell=[0,0],r_ohm=.05) for k in ("power","return")],
             loads=[dict(name="u",cell=[0,0],current_A=[0,1,1])])
    r = diegrid.solve(s,tmp_path)
    np.testing.assert_allclose(r["load_V"]["u"],[1,.95,1-.25/3])
    np.testing.assert_allclose(r["bump_A"][1],[.5,.5])
    assert r["max_residual_A"]<1e-12
    assert ".subckt die p0 p1" in (tmp_path/"die.cir").read_text()
    assert "I0 n0 n1 PWL(" in (tmp_path/"driven.cir").read_text()
    assert diegrid.solve(example("diegrid"))["max_residual_A"]<1e-10


def test_gerber_clear_and_order(tmp_path):
    s = example("gerber")
    r = gerber.solve(s,tmp_path)
    assert r["net_count"]==3 and r["layer_count"]==2
    assert r["copper"][-1]["area_mm2"]==pytest.approx(171-np.pi/4,abs=.0001)
    assert (tmp_path/"imported.kicad_pcb").exists()
    s["stackup"].reverse()
    with pytest.raises(ValueError,match="order"):
        gerber.solve(s)
    p = tmp_path/"bad.gbr"
    for bad in ("G02*", "%TF.FilePolarity,Negative*%", ""):
        p.write_text(Path("examples/top.gbr").read_text().replace("%TO.N,LINK_P*%",bad))
        with pytest.raises(ValueError):
            gerber._read(p,1,2)
    with pytest.raises(ValueError):
        workbench.validate_files(dict(file="../outside.gbr"))


def test_odb_arc_and_surface(tmp_path):
    s = example("odb")
    files = odb._read(s["file"])
    with ZipFile(tmp_path/"arcs.zip","w") as z:
        for k,v in files.items():
            v = v.replace(b"L 2 4.8 28 4.8 0 P 0",b"A 2 4.8 4 2.8 4 4.8 0 P 0 N")
            if k.endswith("bottom/features"):
                v=v.replace(b"SE",b"OB 3 2 H\nOC 1 2 2 2 N\nOC 3 2 2 2 N\nOE\nSE")
            z.writestr(k,v)
    r = odb.solve(dict(s,file=str(tmp_path/"arcs.zip")),tmp_path)
    assert r["arcs"]==1
    assert "(arc " in (tmp_path/"imported.kicad_pcb").read_text()
    assert r["copper"][-1]["area_mm2"]==pytest.approx(261-np.pi,abs=.006)
    with pytest.raises(ValueError,match="radii"):
        ipc._curve((1,0),(0,2),(0,0),False)


def test_ipc_curved_board_profile(tmp_path):
    s=example("ipc_vias")
    text=Path(s["file"]).read_text().replace('<PolyStepSegment x="30" y="0"/>',
        '<PolyStepSegment x="29" y="0"/><PolyStepCurve x="30" y="-1" centerX="29" centerY="-1" clockwise="true"/>')
    path=tmp_path/"rounded.xml"
    path.write_text(text)
    ipc.solve(dict(s,file=str(path)),tmp_path)
    assert (tmp_path/"imported.kicad_pcb").read_text().count("(gr_line")>10


def test_burst_turnaround_and_bank_checks(tmp_path):
    s = example("burst")
    for rank in s["memory"]["ranks"].values():
        lane=rank["lanes"]["Byte0"]
        for p in [rank["clock"],*rank["ca"].values(),lane["strobe"],*lane["data"].values()]:
            p.pop("file",None)
    r = burst.solve(s,tmp_path)
    assert {f["rule"] for f in r["violations"]}=={"rank turn","read_to_write"}
    assert r["bursts"][0]["start"]==50
    s["commands"][3]["cycle"]+=5
    assert burst.solve(s)["violations"]==[]
    s["commands"][0]["op"]="RD"
    assert "RD requires open bank" in {v["rule"] for v in burst.solve(s)["violations"]}


def test_serial_profiles(tmp_path):
    s = example("serial")
    r = serial.solve(s,tmp_path)
    assert r["nyquist_Hz"]==4e9 and r["UI_ps"]==125
    assert len(r["lanes"]["Pair A"]["directions"])==2
    s["profile"] = dict(line_Gbps=16,modulation="PAM4",encoding="user")
    assert serial.solve(s)["lanes"]==r["lanes"]
    s["profile"] = dict(preset="pcie5")
    with pytest.raises(ValueError,match="cover"):
        serial.solve(s)
