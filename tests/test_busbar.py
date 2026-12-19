import json
from pathlib import Path
import numpy as np
import pytest
from emlab import busbar


def example():
    return json.loads(Path("examples/busbar.json").read_text())


def test_parallel_plate_limits():
    d=np.array([.001,.002])
    gap=np.array([.0005])
    sigma=np.array([58e6]*2)
    z=lambda f:busbar.impedance(f,.2,.05,d,gap,sigma,0)[0,0]
    assert z(0).real==pytest.approx(4*np.sum(1/(sigma*d)))
    low=z(1)
    assert low.real==pytest.approx(z(0).real)
    assert low.imag/(2*np.pi)==pytest.approx(4*busbar.MU*(gap[0]+sum(d)/3),rel=1e-6)
    # Two facing surfaces, one skin resistance each.
    assert z(1e8).real==pytest.approx(8*np.sqrt(np.pi*1e8*busbar.MU/sigma[0]))


def test_parallel_returns(tmp_path):
    r=busbar.solve(example(),tmp_path)
    assert (tmp_path/"matrices.csv").exists()
    assert len(r["ranked"])==3
    for key in ("R_ohm","L_H"):
        a=np.array(r[key])
        np.testing.assert_allclose(a,a.transpose(0,2,1),atol=1e-14)
        assert np.min(np.linalg.eigvalsh(a))>0
    item=next(a for a in r["ranked"] if a["returns"]==["Upper","Lower"])
    np.testing.assert_allclose(item["fractions_real"],.5)
    np.testing.assert_allclose(item["fractions_imag"],0,atol=1e-12)
    for a in r["ranked"]:
        np.testing.assert_allclose(np.sum(a["fractions_real"],axis=1),1)
        assert min(a["loss_W"])>0
    assert r["peak_drop_V"]==min(a["peak_drop_V"] for a in r["ranked"])


@pytest.mark.parametrize("key,value",[("return_count",4),("frequency_hz",[1,1]),("gaps_mm",[1]),("width_mm",-1)])
def test_invalid(key,value):
    with pytest.raises(ValueError):
        busbar.solve({**example(),key:value})
