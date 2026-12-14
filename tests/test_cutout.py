import csv
from pathlib import Path
import json
import meshio
import pytest
import numpy as np
from emlab import cutout,network


def example(name):
    return json.loads(Path(f"examples/{name}.json").read_text())


def test_transition(tmp_path):
    spec=example("transition")
    r=cutout.solve(spec,tmp_path)
    assert len(r["mesh"]["barrel_facets"])==2
    assert all(n>0 for n in r["mesh"]["barrel_facets"].values())
    assert r["max_relative_residual"]<1e-7
    field=meshio.read(tmp_path/"field.vtu")
    assert len(field.cells_dict["tetra"])==r["mesh"]["tetrahedra"]
    e=field.cell_data_dict["E_real_V_m"]["tetra"]
    assert np.isfinite(e).all() and np.linalg.norm(e)>0
    s=np.array(r["s_real"])+1j*np.array(r["s_imag"])
    summary,_,_=network.analyze(r["frequency_hz"],s,50,6400)
    assert summary["reciprocity_error"]<1e-7
    assert summary["max_singular_value"]<=1.000001
    assert 25<summary["nyquist"]["group_delay_ps"]<45


def test_straight_and_reference_shift():
    r=cutout.solve(dict(example("cutout"),tan_delta=0,mesh_mm=.4))
    s=np.array(r["s_real"])+1j*np.array(r["s_imag"])
    f=np.array(r["frequency_hz"])
    assert np.max(abs(s.conj().transpose(0,2,1)@s-np.eye(4)))<1e-7
    assert 18<network.analyze(f,s,50,6400)[0]["nyquist"]["group_delay_ps"]<32
    shifted=cutout.shift_reference(s,f,[5,5,8,8])
    np.testing.assert_allclose(abs(s),abs(shifted),atol=1e-13)
    np.testing.assert_allclose(shifted[:,2,0],s[:,2,0]*np.exp(2j*np.pi*f*13e-12))
    with pytest.raises(ValueError):
        cutout.shift_reference(s,f,[0,0])


def test_unsupported_and_open_cases(tmp_path):
    spec=example("transition")
    with pytest.raises(ValueError,match="PEC"):
        cutout.solve(dict(spec,rho_ohm_m=1e-8))
    with pytest.raises(ValueError,match="adjacent"):
        cutout.solve(dict(spec,near_layers=["F.Cu","B.Cu"]))
    source=Path(spec["board"]).read_text()
    path=tmp_path/"open.kicad_pcb"
    path.write_text(source.replace("(start 4 2.1) (end 7","(start 5 2.1) (end 7"))
    with pytest.raises(ValueError,match="Disconnected"):
        cutout.solve(dict(spec,board=str(path)))


def test_matrix_export(tmp_path):
    s=np.zeros((2,4,4),complex)
    s[1]=np.eye(4)
    p=tmp_path/"matrices.csv"
    assert network.matrices(p,[1,2],s,50)=={"Y":0,"Z":1}
    with p.open() as h:
        rows=list(csv.DictReader(h))
    assert len(rows)==32 and float(rows[0]["Z_real_ohm"])==50
    assert float(rows[0]["Y_real_S"])==.02
    assert rows[16]["Z_real_ohm"]==""


def test_conductor_power_balance():
    spec=dict(example("cutout"),tan_delta=0,mesh_mm=.4,conductor="perturbation",
              trace_roughness={"model":"hammerstad","rms_um":1.5})
    r=cutout.solve(spec)
    s=np.array(r["s_real"])+1j*np.array(r["s_imag"])
    smooth=np.array(r["smooth_real"])+1j*np.array(r["smooth_imag"])
    lost=1-np.linalg.norm(s@network.T[0],axis=1)**2
    assert np.all(lost>1-np.linalg.norm(smooth@network.T[0],axis=1)**2)
    # Difference is second order in surface impedance.
    np.testing.assert_allclose(lost,[sum(x.values()) for x in r["loss_fractions"]],rtol=.004)
    np.testing.assert_allclose(s,s.transpose(0,2,1),atol=1e-10)
    with pytest.raises(ValueError,match="skin depths"):
        cutout.solve(dict(spec,frequency_hz=[1e6,2e6]))
