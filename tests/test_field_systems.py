"""Analytic checks for field, terminal coupling and statistical models."""
import json
from pathlib import Path
import meshio
import numpy as np
import pytest
from scipy.special import ndtr
from emlab import board,cavity,duct,interposer,ipc,planes,statistical,wave


def case(name):
    return json.loads(Path("examples/"+name+".json").read_text())


def test_cavity_spectrum(tmp_path):
    s=case("cavity")
    r=cavity.solve(s,tmp_path)
    assert r["max_relative_error"]<.01
    assert r["max_residual"]<1e-7
    # TE resonance associated with the two largest sides.
    assert r["frequency_Hz"][0]==pytest.approx(299792458/3*np.hypot(1/.036,1/.024),rel=.002)
    grid=meshio.read(tmp_path/"modes.vtu")
    assert grid.cell_data["E_1"][0].shape==(2304,3)
    assert np.isfinite(grid.cell_data["H_5"][0]).all()
    assert cavity.solve(dict(s,mu_r=4))["frequency_Hz"][0]==pytest.approx(r["frequency_Hz"][0]/2)
    insert=dict(bounds_mm=[[12,6,0],[24,18,12]],er=6)
    loaded=cavity.solve(dict(s,inserts=[insert]))
    assert loaded["frequency_Hz"][0]<r["frequency_Hz"][0]
    assert "reference_Hz" not in loaded
    insert["bounds_mm"][0][0]+=1
    with pytest.raises(ValueError,match="Align"):
        cavity.solve(dict(s,inserts=[insert]))


def test_parallel_sheet(tmp_path):
    s=case("shunt")
    r=wave.solve(s,tmp_path)
    assert r["energy_error"]<1e-5
    assert r["reflection_error"]<.001 and r["max_complex_error"]<.001
    assert (tmp_path/"guide.s2p").is_file()
    s["shunt"]=dict(z_mm=15,r_ohm=r["reference_ohm"]/2)
    matched=wave.solve(s)
    np.testing.assert_allclose(matched["absorbed_fraction"],.5,atol=.0005)
    s["shunt"]=dict(z_mm=15,c_f=1e-12)
    assert not np.any(wave.solve(s)["absorbed_fraction"])
    s["shunt"]["z_mm"]=3.2
    with pytest.raises(ValueError,match="Align"):
        wave.solve(s)


def test_ipc_antipad_to_sheet(tmp_path):
    s=case("antipads")
    r=ipc.solve(s,tmp_path)
    assert len(r["antipads"])==4 and r["via_count"]==2
    dc=case("ipc_vias_dc")
    dc["board"]=str(tmp_path/"imported.kicad_pcb")
    pcb=board.Board(dc).build({"VDD","GND"})
    assert all(v.land_layers==["F.Cu","B.Cu"] for v in pcb.barrels)
    area=pcb.copper["GND","In1.Cu"].area
    assert area==pytest.approx(28*8-np.pi*(2*.65**2+.5**2),abs=.002)
    r=board.solve(dc)
    assert all(b["depth_mm"]==pytest.approx(.405) for b in r["board"]["barrels"])
    assert r["loads"]["U1"]["load_V"]>0
    path=tmp_path/"bad.xml"
    path.write_text(Path(s["file"]).read_text().replace('padUse="ANTIPAD"','padUse="THERMAL"'))
    with pytest.raises(ValueError,match="ANTIPAD"):
        ipc.solve(dict(s,file=str(path)))


def test_sheet_skin_limits_and_maps(tmp_path):
    s=case("broadplane")
    s["points"]=7
    r=planes.solve(s,tmp_path)
    assert r["mount_pH"]["C1"]==pytest.approx(340*np.arccosh(1/.32))
    assert r["sheet_resistance_ohm"][1]>r["sheet_resistance_ohm"][0]
    fields=meshio.read(tmp_path/"plane.vtu").point_data
    assert np.all(fields["R_mohm"]>=0)
    assert fields["L_pH"].max()==pytest.approx(r["max_spreading_pH"])
    pcb=board.Board(s)
    rho=1.724e-8
    f=np.array([1e-5,1e10])
    rough=planes.sheet_z(s,pcb,f,0)
    del s["power"]["roughness"]
    smooth=planes.sheet_z(s,pcb,f,0)
    assert smooth[0].real==pytest.approx(2*rho/35e-6)
    assert smooth[1]==pytest.approx(2*(1+1j)*np.sqrt(np.pi*planes.MU*f[1]*rho))
    assert rough[1].real>smooth[1].real
    s["shunts"][0]["mount"]["outer_diameter_mm"]=1
    with pytest.raises(ValueError,match="overlap"):
        planes.solve(s)


def test_pin_excitation(tmp_path):
    s=case("planes")
    text=Path(s["board"]).read_text().rstrip()[:-1]
    path=tmp_path/"pin.kicad_pcb"
    path.write_text(text+'''(footprint "Contact" (layer "F.Cu") (at 10 25)
        (property "Reference" "P1")
        (pad "1" smd rect (at 0 0) (size 8 8) (layers "F.Cu") (net 1)))\n)''')
    s.update(points=5,board=str(path))
    s["ports"][0]=dict(name="Supply",pin="P1.1")
    assert planes.solve(s)["residual"]<1e-7
    s["ports"][0]["pin"]="missing"
    with pytest.raises(ValueError,match="pad"):
        planes.solve(s)


def test_terminal_connection_and_search(tmp_path):
    z=np.array([np.diag([2.,4.])],complex)
    b=np.array([[1.],[-1.]])
    loaded,i=interposer.connect(z,b,np.array([[1.]]))
    np.testing.assert_allclose(loaded[0],np.array([[10,8],[8,12]])/7)
    np.testing.assert_allclose(i[0],[[2/7,-4/7]])
    s=case("interposer")
    r=interposer.solve(s,tmp_path)
    import xml.etree.ElementTree as ET
    doc=ET.parse(tmp_path/"connections.svg")
    assert "Package.Board" in "".join(doc.getroot().itertext())
    assert r["blocks"]["PCB"]["mount_pH"]["C1"]==pytest.approx(340*np.arccosh(1/.32))
    assert r["decap_search"]["evaluated"]==27
    assert r["max_link_residual_V"]<1e-8 and r["reciprocity_error_ohm"]<1e-8
    assert not r["sampled_pass"]
    s.pop("decap_search")
    assert interposer.solve(s)["peak_ohm"]>r["peak_ohm"]
    for part in r["decap_search"]["selected"]:
        s["links"].append(part["branch"])
    assert interposer.solve(s)["peak_ohm"]==pytest.approx(r["peak_ohm"])


def test_ber_thresholds():
    p,_=statistical._probability(1,np.array([]),np.array([-1,1]),.25,0)
    assert p==pytest.approx(ndtr(-4))
    pam=np.linspace(-1,1,4)
    p,_=statistical._probability(1,np.array([]),pam,.25,0)
    # Gray PAM4 includes errors across two and three decision thresholds.
    q=1/(3*.25)
    assert p==pytest.approx((3*ndtr(-q)+2*ndtr(-3*q)-ndtr(-5*q))/4)
    p,_=statistical._probability(1,np.array([.5]),np.array([-1,1]),.25,1)
    assert p==pytest.approx((ndtr(-2)+ndtr(-6))/2)


def test_statistical_channel(tmp_path):
    s=case("statistical")
    r=statistical.solve(s,tmp_path)
    assert r["UI_ps"]==125
    assert r["receivers"]["DFE"]["estimated_ber"]<r["receivers"]["Passive"]["estimated_ber"]
    s.update(path=dict(delay_ps=20),line_Gbps=8,modulation="NRZ",rise_ps=6,
             jitter_rms_ps=0,noise_rms=.25,receivers=[dict(name="ideal")])
    assert statistical.solve(s)["receivers"]["ideal"]["estimated_ber"]==pytest.approx(ndtr(-4))
    s["receivers"][0]["tx_ffe"]=[1,.1]
    with pytest.raises(ValueError,match="FIR"):
        statistical.solve(s)


def test_stokes_duct_and_thermal(tmp_path):
    s=case("duct")
    r=duct.solve(s,tmp_path)
    assert abs(r["energy_error_J"])<1e-8
    assert r["transient"][-1]["peak_C"]<r["transient"][100]["peak_C"]
    s.pop("transient")
    assert r["Re"]<1 and r["max_divergence_s"]<1e-9
    assert abs(r["heat_error_W"])<1e-10
    assert r["enclosure_Pa"]+r["duct_Pa"]==pytest.approx(s["pressure_Pa"])
    assert r["peak_C"]>r["outlet_C"]>s["inlet_C"]
    mesh=meshio.read(tmp_path/"flow.vtu")
    assert np.isfinite(mesh.cell_data["temperature_C"][0]).all()
    # In a symmetric 2 by 2 section each axial face sees two no-slip half-cell walls.
    s.update(cells=[5,2,2],solids=[],duct_Pa_s_m3=0)
    h=s["pitch_mm"]*.001
    q=h**3*s["pressure_Pa"]/(5*1.82e-5)
    empty=duct.solve(s)
    assert empty["flow_m3_s"]==pytest.approx(q,abs=1e-16)
    assert empty["peak_C"]==s["inlet_C"]
    s["solids"]=[dict(name="wall",bounds=[[2,0,0],[3,2,2]],k_W_mK=1)]
    with pytest.raises(ValueError,match="connected"):
        duct.solve(s)


def test_slab_recursion():
    s=case("broadplane")
    pcb=board.Board(s)
    f=np.geomspace(100,10e9,31)
    plain=planes.sheet_z(s,pcb,f,0)
    layer=s["return"]
    layer["foil_stack"]=[dict(thickness_um=t,rho_ohm_m=1.724e-8) for t in [10,25]]
    np.testing.assert_allclose(planes.sheet_z(s,pcb,f,0),plain,rtol=1e-12)
    layer["foil_stack"][0]["rho_ohm_m"]*=2
    coated=planes.sheet_z(s,pcb,f,0)
    assert coated[-1].real>plain[-1].real
    layer["foil_stack"][0]["thickness_um"]=20
    with pytest.raises(ValueError,match="sum"):
        planes.sheet_z(s,pcb,f,0)


def test_serial_receiver_reuse():
    from emlab import serial
    s=case("serialrx")
    r=serial.solve(s)
    for lane in s["lanes"]:
        model=r["lanes"][lane["name"]]["receiver"]
        assert model["UI_ps"]==r["UI_ps"]
        assert model["best"] in model["receivers"]
    s["receiver"]["path"]={}
    with pytest.raises(ValueError,match="inherits"):
        serial.solve(s)
