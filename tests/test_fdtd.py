import json
from pathlib import Path

import numpy as np
import pytest
from scipy.constants import c, epsilon_0
from emlab import fdtd


def example(**changes):
    return dict(json.loads(Path("examples/fdtd.json").read_text()),**changes)


def reference(f,layers):
    # Independent continuum characteristic matrices on the E, Z0 H state.
    m=np.eye(2)
    for layer in layers:
        if "sheet_ohm" in layer:
            m=m@np.array([[1,0],[fdtd.Z0/layer["sheet_ohm"],1]])
            continue
        w=2*np.pi*f
        eps=layer.get("er",1)-1j*layer.get("sigma_S_m",0)/(w*epsilon_0)
        if "debye" in layer:
            p=layer["debye"]
            eps+=p["delta_er"]/(1+1j*w*p["tau_ps"]*1e-12)
        mu=layer.get("mr",1)
        angle=w*np.sqrt(eps*mu)*layer["thickness_mm"]*1e-3/c
        zn=np.sqrt(mu/eps)
        co=np.cos(angle)
        si=1j*np.sin(angle)
        m=m@np.array([[co,si*zn],[si/zn,co]])
    return (m[0].sum()-m[1].sum())/m.sum(),2/m.sum()


def errors(spec,folder):
    result=fdtd.solve(spec,folder)
    sweep=np.genfromtxt(folder/"sweep.csv",delimiter=",",names=True)
    f=sweep["frequency_Hz"]
    theory=np.array([reference(hz,spec["layers"]) for hz in f])
    measured=np.column_stack((sweep["r_real"]+1j*sweep["r_imag"],sweep["t_real"]+1j*sweep["t_imag"]))
    return result,float(np.max(abs(theory-measured))),sweep


def test_vacuum(tmp_path):
    r,err,table=errors(example(layers=[dict(thickness_mm=10)]),tmp_path)
    assert r["max_reflection"]<1e-10 and err<1e-10
    assert r["tail_field_ratio"]<1e-10
    assert np.max(abs(table["absorbed_fraction"]))<1e-10


def test_sheet(tmp_path):
    spec=example(layers=[dict(sheet_ohm=fdtd.Z0/2)])
    result,err,table=errors(spec,tmp_path)
    assert result["max_transmission"]==pytest.approx(.5,abs=1e-10)
    assert err<1e-10
    np.testing.assert_allclose(table["absorbed_fraction"],.5,atol=1e-10)


@pytest.mark.parametrize("stack",[
    [dict(er=4,thickness_mm=8)],
    [dict(er=3.1,mr=1.4,sigma_S_m=1,thickness_mm=6)],
    example()["layers"]])
def test_refinement(stack,tmp_path):
    _,coarse,_=errors(example(layers=stack,dx_mm=.4),tmp_path)
    result,fine,sweep=errors(example(layers=stack,dx_mm=.2),tmp_path)
    assert fine<.002 and fine<.35*coarse
    assert min(sweep["absorbed_fraction"])>-1e-7
    assert result["frames"]==160
    assert "fieldIndex" in (tmp_path/"report.html").read_text(encoding="utf8")
    fields=np.genfromtxt(tmp_path/"fields.csv",delimiter=",",names=True)
    assert len(set(fields["time_s"]))==160
    assert np.isnan(fields["H_half_step_A_m"]).sum()==160


def test_padding_and_amplitude(tmp_path):
    r,_,table=errors(example(air_cells=12),tmp_path)
    _,_,changed=errors(example(air_cells=56,amplitude_V_m=2),tmp_path)
    np.testing.assert_allclose(table["t_real"],changed["t_real"],atol=1e-9)
    assert r["min_shielding_dB"]==pytest.approx(13.112,abs=.001)


@pytest.mark.parametrize("change",[
    dict(layers=[dict(sheet_ohm=0)]),dict(layers=[dict(er=5,thickness_mm=.15)]),
    dict(layers=[dict(thickness_mm=1,er=.1)]),dict(dx_mm=2),
    dict(duration_ns=.001),dict(air_cells=1),dict(layers=[])])
def test_invalid(change):
    with pytest.raises(ValueError):
        fdtd.solve(example(**change))
