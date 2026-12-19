import json
from pathlib import Path
import numpy as np
import pytest
import skrf
from emlab.planarwave import solve
from emlab.planes import MU,EPS


def example():
    return json.loads(Path("examples/planarwave.json").read_text())


def test_line_limit(tmp_path):
    spec=example()
    path=tmp_path/"line.kicad_pcb"
    path.write_text(Path("examples/planes.kicad_pcb").read_text().replace("0.018","0"))
    z0=np.sqrt(MU/(EPS*4.2))*.15/50
    spec.update(board=str(path),mesh_mm=2.5,skin_effect=False,rho_ohm_m=0,reference_ohm=z0,
                frequency_hz=[1e8,2e8,4e8])
    r=solve(spec)
    s=np.array(r["s_real"])+1j*np.array(r["s_imag"])
    phase=2*np.pi*np.array(spec["frequency_hz"])*np.sqrt(MU*EPS*4.2)*.08
    np.testing.assert_allclose(s[:,0,0],0,atol=.001)
    np.testing.assert_allclose(s[:,1,0],np.exp(-1j*phase),atol=.001)
    assert r["max_singular_value"]==pytest.approx(1)
    assert abs(r["peak_accepted_W"])<1e-10


def test_reciprocal_and_passive(tmp_path):
    r=solve(example(),tmp_path)
    assert r["peak_accepted_W"]>0 and r["max_singular_value"]<1
    s=skrf.Network(str(tmp_path/"channel.s2p")).s
    np.testing.assert_allclose(s[:,1,0],s[:,0,1])
    np.testing.assert_allclose(s,np.array(r["s_real"])+1j*np.array(r["s_imag"]))


def test_superposition():
    spec=example()
    spec.update(frequency_hz=[1e8,2e8],drives=[
        dict(type="voltage_V",amplitude=1,port=1),
        dict(type="plane_wave_V_m",amplitude=.5/.00015,phase_deg=180,port=1)])
    assert max(solve(spec)["port_peak_rms_V"])<1e-12


@pytest.mark.parametrize("change",[dict(frequency_hz=[0,1]),dict(axis="y"),dict(reference_ohm=0)])
def test_invalid(change):
    with pytest.raises(ValueError):
        solve(dict(example(),**change))
