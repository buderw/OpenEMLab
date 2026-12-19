from pathlib import Path
import json
import numpy as np
import pytest
import meshio
from emlab import particle, fdtd


def example():
    return json.loads(Path("examples/particle.json").read_text())


def test_electric(tmp_path):
    s=dict(example(),magnetic_T=[0,0,0])
    r=particle.solve(s,tmp_path)
    t=s["steps"]*s["dt_s"]
    a=s["charge_C"]/s["mass_kg"]*np.array(s["electric_V_m"])
    np.testing.assert_allclose(r["final_m"],np.array(s["velocity_m_s"])*t+a*t*t/2)
    assert abs(r["energy_error_J"])<abs(r["work_J"])*1e-10
    assert len(meshio.read(tmp_path/"trajectories.vtu").points)==s["steps"]+1


def test_cyclotron():
    s=dict(example(),electric_V_m=[0,0,0])
    w=abs(s["charge_C"])*.001/s["mass_kg"]
    s["dt_s"]=2*np.pi/(w*s["steps"])
    r=particle.solve(s)
    assert r["peak_speed_m_s"]==pytest.approx(np.linalg.norm(s["velocity_m_s"]),rel=1e-12)
    assert np.linalg.norm(r["final_m"][:2])<.0002*1e5/w


def test_fdtd(tmp_path):
    data=json.loads(Path("examples/fdtd.json").read_text())
    fdtd.solve(data,tmp_path)
    s=dict(example(),velocity_m_s=[0,0,0],electric_V_m=[0,0,0],magnetic_T=[0,0,0],
           dt_s=2e-12,steps=300,file=str(tmp_path/"fields.csv"))
    r=particle.solve(s)
    assert r["final_m_s"][1]<0 and r["final_m"][2]==0
    with pytest.raises(ValueError):
        particle.solve(dict(s,start_s=1))


@pytest.mark.parametrize("change",[dict(dt_s=.01),dict(velocity_m_s=[1e8,0,0]),dict(mass_kg=-1)])
def test_reject(change):
    with pytest.raises(ValueError):
        particle.solve(dict(example(),**change))
