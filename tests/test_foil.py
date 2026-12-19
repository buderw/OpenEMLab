import json
from pathlib import Path
import numpy as np
import pytest
import skrf

from emlab import foil


def example():
    return json.loads(Path("examples/foil.json").read_text())


def test_groiss():
    f = np.array([1e6,1e9,1e12])
    delta = 1/np.sqrt(np.pi*f[1]*foil.MU*58e6)
    z = foil._surface(dict(model="groiss",rms_um=delta*5e5),f)
    raw = foil._surface(dict(model="smooth"),f)
    assert raw[1]==pytest.approx((1+1j)/(delta*58e6))
    np.testing.assert_allclose(z/raw,1+np.exp(-(f[1]/f)**.8))


def test_gradient_refine():
    f = np.array([1e9,1e10])
    smooth = foil._surface(dict(model="smooth"),f)
    gradient = lambda rms,n:foil._surface(dict(model="gradient",rms_um=rms,layers=n),f)
    np.testing.assert_allclose(gradient(0,32),smooth)
    assert np.all(gradient(.5,128).real>smooth.real)
    fine = gradient(.5,512)
    assert np.all(abs(gradient(.5,128)-fine)<abs(gradient(.5,32)-fine))
    np.testing.assert_allclose(gradient(.5,128),fine,rtol=.001)


def test_link(tmp_path):
    spec = example()
    r = foil.solve(spec,tmp_path)
    net = skrf.Network(str(tmp_path/"channel.s2p"))
    assert np.max(np.linalg.svd(net.s,compute_uv=False))<1
    np.testing.assert_allclose(net.s[:,0,1],net.s[:,1,0])
    assert r["peak_loss_dB"]==pytest.approx(-20*np.log10(min(abs(net.s[:,1,0]))))
    spec["upper"] = dict(model="linked",face="upper",file=str(tmp_path/"impedance.json"))
    assert foil.solve(spec)["peak_loss_dB"]==r["peak_loss_dB"]
    spec["frequency_hz"]=[1e8,2e10]
    with pytest.raises(ValueError,match="cover"):
        foil.solve(spec)


@pytest.mark.parametrize("key,value",[("gap_mm",-1),("upper",dict(model="gradient",rms_um=-.1)),
                                       ("lower",dict(model="smooth",rms_um=.1))])
def test_invalid(key,value):
    with pytest.raises(ValueError):
        foil.solve(dict(example(),**{key:value}))
