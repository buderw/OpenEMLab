from pathlib import Path
import json

import numpy as np
import pytest
from scipy.integrate import solve_ivp

from emlab import vibration


def example():
    return json.loads(Path("examples/vibration.json").read_text())


def test_bare_plate_frequency_and_resonance():
    spec = example()
    spec.pop("shock")
    spec.update(components=[],orders=[1,1],probes_mm={})
    a,b = np.array(spec["size_mm"])*.001
    h = .001*spec["thickness_mm"]
    rigidity = 21e9*h**3/(12*(1-.22**2))
    omega = np.pi**2*(1/a**2+1/b**2)*np.sqrt(rigidity/(1850*h))
    spec["sweep"] = dict(band_Hz=[20,2000],points=2,peak_g=1)
    r = vibration.solve(spec)
    assert r["first_mode_Hz"]==pytest.approx(omega/(2*np.pi))
    q = vibration.G*(16/np.pi**2)/(2*spec["damping_ratio"]*omega**2)
    assert r["cases"]["Sweep"]["peak_relative_mm"]==pytest.approx(q*1000)
    factor = 21e9*h/2/(1-.22**2)*q*np.pi**2/1e6
    sx,sy = factor*(a**-2+.22/b**2),factor*(b**-2+.22/a**2)
    assert r["peak_board_MPa"]==pytest.approx(np.sqrt(sx*sx+sy*sy-sx*sy))


def test_shock_matches_independent_ivp():
    omega = np.array([1200.])
    gamma = np.array([1.7])
    damping = .035
    cfg = dict(peak_g=80,duration_ms=3,ringdown_cycles=2)
    t,base,q,acc = vibration._pulse(omega,gamma,damping,cfg)
    def ode(time,x):
        force = 80*vibration.G*np.sin(np.pi*time/.003) if time<.003 else 0.
        return x[1],-omega[0]**2*x[0]-2*damping*omega[0]*x[1]-gamma[0]*force
    ref = solve_ivp(ode,(0,t[-1]),[0.,0.],t_eval=t,rtol=1e-11,atol=1e-13)
    np.testing.assert_allclose(q[0],ref.y[0],atol=1e-11)
    np.testing.assert_allclose(acc[0],[ode(u,x)[1] for u,x in zip(t,ref.y.T)],atol=1e-5)
    assert base.max()==pytest.approx(80*vibration.G)


def test_drop_components_and_report(tmp_path):
    s = example()
    r = vibration.solve(s,tmp_path)
    json.dumps(r,allow_nan=False)
    assert (tmp_path/"report.html").is_file()
    assert r["first_mode_Hz"]<vibration.solve(dict(s,components=[]))["first_mode_Hz"]
    assert {x["name"] for x in r["violations"]}=={"U2","U3"}
    shock = r["cases"]["Shock"]
    assert shock["velocity_change_m_s"]==pytest.approx(1.1*np.sqrt(2*vibration.G*.15))
    data = shock["components"]["U1"]
    assert data["inertial_load_N"]==pytest.approx(data["peak_g"]*vibration.G*.006)
    s["shock"]["height_m"]*=4
    assert vibration.solve(s)["cases"]["Shock"]["peak_MPa"]==pytest.approx(2*shock["peak_MPa"])


def test_complex_stress_peak():
    rng=np.random.default_rng(9)
    stress=rng.normal(size=(3,9))+1j*rng.normal(size=(3,9))
    phases=np.linspace(0,np.pi,20000)
    x,y,t=(stress[:,:,None]*np.exp(1j*phases)).real
    expected=np.sqrt(x*x-x*y+y*y+3*t*t).max(axis=1)
    np.testing.assert_allclose(vibration._equivalent(stress),expected,rtol=1e-7)


@pytest.mark.parametrize("bad",[
    {"damping_ratio":1}, {"orders":[0,1]},
    {"shock":{"height_m":1,"peak_g":4,"duration_ms":1}},
    {"components":[{"name":"U","package":"memory","xy_mm":[2,20]}]}
])
def test_invalid_inputs(bad):
    with pytest.raises(ValueError):
        vibration.solve(dict(example(),**bad))
