import json
from pathlib import Path
import numpy as np
import pytest
from scipy.special import lambertw
from emlab import circuit, harmonic


def example():
    return json.loads(Path("examples/harmonic.json").read_text())


def test_rc_sidebands(tmp_path):
    spec=dict(devices=["V1 i 0 DC 1 AC 2 90","R1 i o 1k","C1 o 0 1n"],
              probe=["o","0"],fundamental_hz=1e6,harmonics=4,
              sideband=dict(offset_hz=1e4,inject=["o","0"]))
    r=harmonic.solve(spec,tmp_path)
    assert r["dc_V"]==pytest.approx(1)
    assert complex(r["peak_real_V"][1],r["peak_imag_V"][1])==pytest.approx(2j/(1+2j*np.pi))
    s=r["sidebands"]
    z=np.array(s["real_ohm"])+1j*np.array(s["imag_ohm"])
    assert z[4]==pytest.approx(1000/(1+.02j*np.pi))
    assert max(abs(np.delete(z,4)))<1e-12
    assert (tmp_path/"sidebands.csv").is_file()


def test_network_matches_series_resistor():
    spec=example()
    r=harmonic.solve(spec)
    del spec["network"]
    spec["devices"].append("R2 launch out 10")
    direct=harmonic.solve(spec)
    assert 10<r["thd_percent"]<20
    for name in ["peak_real_V","peak_imag_V"]:
        np.testing.assert_allclose(r[name],direct[name],atol=1e-11)
    for name in ["real_ohm","imag_ohm"]:
        np.testing.assert_allclose(r["sidebands"][name],direct["sidebands"][name],atol=1e-10)


def test_static_diode_against_lambert_w():
    spec=dict(devices=["V1 i 0 DC 0.57 AC 0.1","R1 i o 100","D1 o 0 dideal"],
              probe=["o","0"],fundamental_hz=1e6,harmonics=24,
              sideband=dict(offset_hz=1e4,inject=["o","0"]))
    r=harmonic.solve(spec)
    u=.57+.1*np.cos(np.arange(4096)*2*np.pi/4096)+100*circuit._IS
    w=lambertw(100*circuit._IS/circuit._VT*np.exp(u/circuit._VT)).real
    exact=np.fft.fft(u-circuit._VT*w)/4096
    assert r["dc_V"]==pytest.approx(exact[0].real,abs=1e-10)
    np.testing.assert_allclose(r["peak_real_V"][1:8],2*exact[1:8].real,atol=1e-9)
    z=np.fft.fft(100/(1+w))/4096
    np.testing.assert_allclose(r["sidebands"]["real_ohm"][21:28],z[np.arange(-3,4)].real,atol=1e-7)


@pytest.mark.parametrize("key,value",[("fundamental_hz",1e9),("harmonics",0),
                                      ("sideband",dict(offset_hz=5e6,inject=["out","0"]))])
def test_invalid(key,value):
    with pytest.raises(ValueError):
        harmonic.solve(dict(example(),**{key:value}))
