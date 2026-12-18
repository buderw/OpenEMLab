import numpy as np
import pytest
from emlab import ring, ring_gap
from benchmarks.ring import peaks


def test_scale_invariance_and_modes():
    def solve(scale):
        study=ring.solve(14*scale,2*scale,scale,.03*scale,4.,cells=4,sectors=96)
        assert max(m["residual"] for m in study["modes"])<1e-6
        return np.array([m["frequency_hz"] for m in study["modes"]])
    f=solve(1)
    np.testing.assert_allclose(2*solve(2),f,rtol=1e-7)
    np.testing.assert_allclose(f/f[0],[1,2,3],rtol=.05)


def test_boundary_and_mask():
    params=dict(radius_mm=15,width_mm=3,height_mm=1.5,foil_mm=.035,er=4.3,
                cells=4,sectors=96,harmonics=(1,))
    def mode(**kw):
        return ring.solve(**params,**kw)["modes"][0]["frequency_hz"]
    assert mode(mask_mm=.02,mask_er=4)<mode()
    with pytest.raises(ValueError,match="geometry"):
        mode(padding=12.)


def test_loading_and_peaks():
    def cap(gap):
        return ring_gap.capacitance(15.,3.,1.5,.035,4.,gap,3.)
    assert cap(.2)>cap(.5)>0
    f=np.array([1.,2.,3.])*1e9
    np.testing.assert_allclose(ring_gap.loaded(f,[50]*3,0),f)
    assert np.all(ring_gap.loaded(f,[50]*3,cap(.2))<f)
    with pytest.raises(ValueError,match="three"):
        peaks(np.arange(501),np.zeros(501))
