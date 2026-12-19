import csv
import json
from pathlib import Path
import numpy as np
import pytest
from emlab.rfscene import solve,C


def base():
    return dict(times_s=[0,1],transmitters=[dict(name="tx",xyz_m=[0,0,1],frequency_hz=C*10,power_W=2)],
                receivers=[dict(name="rx",xyz_m=[4,0,1])])


def test_friis_and_motion(tmp_path):
    s=base()
    s["receivers"][0]["velocity_m_s"]=[.025,0,0]
    r=solve(s,tmp_path)
    assert r["peak_W_m2"]==pytest.approx(2/(4*np.pi*16))
    assert r["peak_received_W"]==pytest.approx(2*(.1/(4*np.pi*4))**2)
    with (tmp_path/"sweep.csv").open() as stream:
        a,b=csv.DictReader(stream)
    assert float(b["H_imag"])==pytest.approx(-.1/(4*np.pi*4.025))
    assert float(a["first_s"])==pytest.approx(4/C)


def test_image():
    s=base()
    s["panels"]=[dict(low_m=[1,-1,0],high_m=[3,1,0],magnitude=1,phase_deg=180)]
    value=solve(s)
    field=.25-np.exp(-20j*np.pi*np.sqrt(20))/np.sqrt(20)
    assert value["peak_W_m2"]==pytest.approx(2*abs(field)**2/(4*np.pi))
    s["panels"][0]["high_m"][0]=1.9
    assert solve(s)["peak_W_m2"]==solve(base())["peak_W_m2"]


def test_block():
    s=base()
    s["panels"]=[dict(low_m=[2,-1,0],high_m=[2,1,2],magnitude=1,phase_deg=0)]
    assert solve(s)["blocked_samples"]==2
    assert solve(s)["peak_received_W"]==0


def test_antenna():
    s=base()
    s["transmitters"][0].update(axis=[1,0,0],cosine_order=3)
    s["receivers"][0].update(axis=[1,0,0],cosine_order=2)
    assert solve(s)["peak_W_m2"]==pytest.approx(8*solve(base())["peak_W_m2"])
    assert solve(s)["peak_received_W"]==0


def test_example(tmp_path):
    r=solve(json.loads(Path("examples/rfscene.json").read_text()),tmp_path)
    assert 0<r["mean_W_m2"]<r["p95_W_m2"]<=r["peak_W_m2"]
    assert r["channels"]==44


@pytest.mark.parametrize("key,v",[("times_s",[1,0]),("transmitters",[]),("panels",[
    dict(low_m=[0,0,0],high_m=[1,1,1],magnitude=1,phase_deg=0)])])
def test_invalid(key,v):
    with pytest.raises(ValueError):
        solve({**base(),key:v})
