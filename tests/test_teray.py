import numpy as np
import pytest

from benchmarks.teray_filter import artwork
from benchmarks.teray_compare import common,summarize,waves
from benchmarks.teray_fdtd import grid


def test_via_tool_and_modal_coordinates():
    raw="%FSLAX44Y44*%\n%MOMM*%\n%ADD13C,0.5080*%\nD13*X10000Y20000D02*D03*X30000D02*D03*"
    _,pads=artwork(raw,13)
    np.testing.assert_array_equal(pads,[[1,2],[3,2]])
    with pytest.raises(ValueError):
        artwork(raw,17)


def test_exact_common_samples_only():
    f=np.arange(1,5)*1e9
    assert common(f,f[::2]).tolist()==[0,2]
    for invalid in (np.array([2.2e9]),np.array([5e9])):
        with pytest.raises(ValueError):
            common(f,invalid)
    r=summarize(f,np.array([.5,.75,.1,.1]),np.array([1,.25,.1,.1]))
    assert r["measured_passband_samples"]==1
    assert r["best_sample_GHz"]==2
    assert r["at_best_measured_sample_dB"]==pytest.approx(-6.0206,abs=.0001)


def test_voltage_current_decomposition(tmp_path):
    # Unit wave incident at port one, matched output and one sample of delay.
    for kind,columns in [("ut",[[1,0],[0,.5]]),("it",[[.02,0],[0,-.01]])]:
        for i,column in enumerate(columns,1):
            np.savetxt(tmp_path/f"port_{kind}_{i}",np.c_[[0,1e-10],column])
    s=waves(tmp_path,np.array([2.5e9]),0)
    np.testing.assert_allclose(s,[[0,-.5j]],atol=1e-12)


@pytest.mark.parametrize("pitch",[.09,.075])
def test_grid_resolves_ports_and_resonators(pitch):
    x=grid(5.0225,54.0175,13,46,pitch)
    assert np.all(np.diff(x)>0) and 5.0225 in x and 54.0175 in x
    assert max(np.diff(x[(x>=13)&(x<=46)]))<=pitch+1e-12
