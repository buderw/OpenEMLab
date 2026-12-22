import json
from pathlib import Path

import numpy as np
import pytest

from emlab import cutout,mesh_adapt


def coupon(**changes):
    spec=json.loads(Path("examples/cutout.json").read_text())
    spec.update(frequency_hz=[2e9,5e9],mesh_mm=.5,cells_per_ply=1)
    return dict(spec,**changes)


def test_mark():
    assert mesh_adapt.mark(np.array([1,3,2,4]),.7).tolist()==[3,1]
    with pytest.raises(ValueError):
        mesh_adapt.mark(np.zeros(5),.5)


def test_mesh_loop():
    spec=coupon(adaptive_mesh=dict(passes=3,fraction=.4,tolerance=1))
    result=cutout.solve(spec)
    history=result["adaptive_mesh"]["history"]
    assert result["adaptive_mesh"]["stable"] and len(history)==3
    assert history[0]["tetrahedra"]==cutout.solve(coupon())["mesh"]["tetrahedra"]
    assert history[0]["tetrahedra"]<history[1]["tetrahedra"]<history[2]["tetrahedra"]
    s=np.array(result["s_real"])+1j*np.array(result["s_imag"])
    np.testing.assert_allclose(s,s.transpose(0,2,1),atol=1e-8)
    assert max(np.linalg.norm(s,axis=(1,2),ord=2))<=1.000001
    early=cutout.solve(coupon(adaptive_mesh=dict(passes=1,tolerance=1)))
    assert not early["adaptive_mesh"]["stable"]
    assert early["adaptive_mesh"]["history"][1]["peak_complex_change"]==pytest.approx(history[1]["peak_complex_change"])


@pytest.mark.parametrize("settings",[dict(passes=True),dict(fraction=0),dict(tolerance=np.nan),dict(foo=2)])
def test_reject_invalid(settings):
    with pytest.raises(ValueError):
        cutout.solve(coupon(adaptive_mesh=settings))


def test_vertical_check_keeps_primary_sweep():
    a=cutout.solve(coupon(adaptive_mesh=dict(passes=1)))
    b=cutout.solve(coupon(adaptive_mesh=dict(passes=1,vertical_check=True)))
    audit=b["adaptive_mesh"]["vertical_check"]
    assert audit["tetrahedra"]==2*b["mesh"]["tetrahedra"]
    assert a["s_real"]==b["s_real"] and a["s_imag"]==b["s_imag"]
    delta=(np.array(audit["s_real"])-a["s_real"])+1j*(np.array(audit["s_imag"])-a["s_imag"])
    assert abs(delta).max()==pytest.approx(audit["peak_complex_change"])
    with pytest.raises(ValueError,match="vertical_check"):
        cutout.solve(coupon(air_cells=10,adaptive_mesh=dict(vertical_check=True)))


def test_mesh_budget():
    with pytest.raises(cutout.MeshLimitError):
        cutout.solve(coupon(adaptive_mesh={},max_tetrahedra=1))
    with pytest.raises(ValueError,match="discrete"):
        cutout.solve(coupon(adaptive_mesh={},adaptive_sweep={}))
