import json
from pathlib import Path

import numpy as np
import pytest

from emlab import rfarray


def isotropic():
    return dict(frequency_Hz=rfarray.C, layout=dict(count=[1,1],pitch_mm=[500,500]),
                steer=dict(theta_deg=0,phi_deg=0),tx_dBm=0,efficiency=1.,step_deg=2)


def test_sphere_and_half_wave_pair():
    s=isotropic()
    s["efficiency"]=.5
    r=rfarray.solve(s)
    assert r["peak_gain_dBi"]==pytest.approx(-10*np.log10(2))
    s.update(efficiency=1,layout=dict(count=[2,1],pitch_mm=[500,500]))
    r=rfarray.solve(s)
    assert r["target_gain_dBi"]==pytest.approx(10*np.log10(2),abs=.001)
    s["steer"]["theta_deg"]=90
    r=rfarray.solve(s)
    assert r["target_gain_dBi"]==pytest.approx(10*np.log10(2),abs=.001)
    np.testing.assert_allclose(r["phases_deg"],[90,-90])
    s.update(layout=dict(positions_mm=[[10,20,0],[510,20,0]]))
    assert rfarray.solve(s)["target_gain_dBi"]==pytest.approx(r["target_gain_dBi"])
    s.update(phase_bits=2,phase_offset_deg=[15,-20],amplitude=[1,.5])
    assert rfarray.solve(s)["target_gain_dBi"]==pytest.approx(10*np.log10(2.25/1.25),abs=.001)


def test_interference_and_diffraction():
    s=isotropic()
    fs=20*np.log10(4*np.pi*100)
    s["links"]=[dict(name="rx",theta_deg=25,phi_deg=45,rx_gain_dBi=0,distance_m=100,
                     noise_dBm=-fs,required_sinr_dB=0,
                     interferers=[dict(name="i",eirp_dBm=0,distance_m=100,rx_gain_dBi=0)])]
    r=rfarray.solve(s)["links"]["rx"]
    assert r["received_dBm"]==pytest.approx(-fs)
    assert r["sinr_dB"]==pytest.approx(-10*np.log10(2))
    assert r["passes_margin"] is False
    s["links"][0]["edge"]=dict(from_tx_m=50,height_above_los_m=0)
    r=rfarray.solve(s)["links"]["rx"]
    assert r["diffraction_dB"]==pytest.approx(6.03,abs=.01)
    s["links"][0]["edge"]["from_tx_m"]=101
    with pytest.raises(ValueError,match="edge"):
        rfarray.solve(s)
    s["links"][0].pop("edge")
    s["links"][0]["distance_m"]=1
    assert rfarray.solve(s)["links"]["rx"]["passes_margin"] is None


def test_periodic_pattern(tmp_path):
    p=tmp_path/"element.csv"
    p.write_text("theta_deg,phi_deg,power_dB\n0,0,0\n0,180,0\n90,0,0\n90,180,-10\n180,0,0\n180,180,0\n")
    sample=rfarray._element(dict(file=p))
    np.testing.assert_allclose(sample(90,np.array([0,90,180,270,360])),[1,.55,.1,.55,1])
    p.write_text(p.read_text()+"90,360,-10\n")
    with pytest.raises(ValueError,match="seam"):
        rfarray._element(dict(file=p))
    p.write_text(p.read_text().replace("90,360,-10\n","").replace("90,180,-10\n",""))
    with pytest.raises(ValueError,match="complete"):
        rfarray._element(dict(file=p))


def test_report_round_trip(tmp_path):
    cfg=json.loads(Path("examples/rfarray.json").read_text())
    r=rfarray.solve(cfg,tmp_path)
    json.dumps(r,allow_nan=False)
    assert (tmp_path/"report.html").is_file()
    s=isotropic()
    s.update(element=dict(file=tmp_path/"pattern.csv"),efficiency=cfg["efficiency"])
    assert rfarray.solve(s)["peak_gain_dBi"]==pytest.approx(r["peak_gain_dBi"])
    with pytest.raises(ValueError,match="weight"):
        rfarray.solve(dict(cfg,amplitude=[1,1]))
    with pytest.raises(ValueError,match="Duplicate"):
        rfarray.solve(dict(s,layout=dict(positions_mm=[[0,0,0]]*2)))
