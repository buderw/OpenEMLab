import json
from pathlib import Path
import numpy as np
import pytest
from emlab import wavecell


def slab():
    return dict(columns=8,step_mm=.25,layers=[dict(rows=15,er=4)],air_rows=10,
                pml_rows=24,angle_deg=35,frequency_hz=[1e10,1.1e10])


@pytest.mark.parametrize("angle", [0,35,-35])
def test_te_slab(angle):
    result=wavecell.solve(dict(slab(),angle_deg=angle))
    b=np.deg2rad(angle)
    q=np.sqrt(4-np.sin(b)**2)
    u=(np.cos(b)-q)/(np.cos(b)+q)
    for f,row in zip(slab()["frequency_hz"],result["sweep"]):
        w=np.exp(2j*np.pi*f*.00375*q/299792458)
        r=u*(1-w*w)/(1-u*u*w*w)
        t=(1-u*u)*w/(1-u*u*w*w)*np.exp(-2j*np.pi*f*.00375*np.cos(b)/299792458)
        assert abs(complex(row["r_real"],row["r_imag"])-r)<.002
        assert abs(complex(row["t_real"],row["t_imag"])-t)<.002
        assert abs(row["balance_error"])<.00001


def test_pml_depth():
    coarse=wavecell.solve(dict(slab(),pml_rows=6))
    fine=wavecell.solve(slab())
    assert fine["max_balance_error"]<coarse["max_balance_error"]/10


def test_vacuum():
    r=wavecell.solve(dict(slab(),layers=[dict(rows=5,er=1)]))
    for row in r["sweep"]:
        assert row["T"]==pytest.approx(1)
        assert row["R"]==0


def test_absorbing_grating(tmp_path):
    spec=json.loads(Path("examples/wavecell.json").read_text())
    r=wavecell.solve(spec,tmp_path)
    assert (tmp_path/"sweep.csv").is_file()
    assert (tmp_path/"report.html").is_file()
    assert r["max_balance_error"]<.002
    assert all(x["absorption"]>0 for x in r["sweep"])
    spec["layers"][1].update(first=0,stop=16)
    shifted=wavecell.solve(spec)
    np.testing.assert_allclose([x["R"] for x in r["sweep"]],[x["R"] for x in shifted["sweep"]])


def test_diffraction():
    spec=dict(slab(),columns=48,step_mm=1,angle_deg=0,pml_rows=40,
              layers=[dict(rows=3,er=3,first=0,stop=20)])
    r=wavecell.solve(spec)
    for row in r["sweep"]:
        assert row["propagating_orders"]==3
        assert row["R"]>row["r_real"]**2+row["r_imag"]**2+.001
        assert abs(row["balance_error"])<.002


@pytest.mark.parametrize("settings",[dict(step_mm=5),dict(pml_rows=0),dict(layers=[dict(rows=3,er=1,tan_delta=-1)])])
def test_validation(settings):
    with pytest.raises(ValueError):
        wavecell.solve(dict(slab(),**settings))
