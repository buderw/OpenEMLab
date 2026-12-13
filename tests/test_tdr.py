import json

import numpy as np
import pytest

from emlab.tdr import solve


def through(delay_ps=250.0):
    f = np.linspace(0, 40e9, 401)
    mixed = np.zeros((len(f), 4, 4), complex)
    mixed[:,0,1] = mixed[:,1,0] = np.exp(-2j*np.pi*f*delay_ps*1e-12)
    return f,mixed


def test_matched_through_transit_and_edge():
    f,m = through(253.7)
    summary, charts = solve(f,m,50,70)
    json.dumps([summary,charts],allow_nan=False)
    assert summary["warnings"] == []
    assert summary["forward_50pct_ps"] == pytest.approx(253.7,abs=0.01)
    assert summary["reverse_50pct_ps"] == pytest.approx(253.7,abs=0.01)
    assert summary["near_max_ohm"] == 100
    assert summary["far_min_ohm"] == 100
    tx = charts[-1]
    lo,hi = np.interp([0.1,0.9],tx["lines"]["forward"],tx["x"])
    assert hi-lo == pytest.approx(70,abs=0.2)


def test_delayed_resistive_load_from_both_ends():
    f,m = through()
    # 120 ohms differential behind a 500 ps line and 80 ohms behind
    # a 200 ps line. The reflected step arrives after a round trip.
    m[:]=0
    m[:,0,0] = (20/220)*np.exp(-2j*np.pi*f*1e-9)
    m[:,1,1] = (-20/180)*np.exp(-2j*np.pi*f*0.4e-9)
    summary,charts = solve(f,m,50,70)
    z,rho,_ = charts
    assert summary["forward_50pct_ps"] is None
    for label,ohms,arrival in [("near",120,1000),("far",80,400)]:
        line = z["lines"][label]
        np.testing.assert_allclose(np.interp([100,1500],z["x"],line),[100,ohms],atol=1e-6)
        reflection = np.interp(arrival,rho["x"],rho["lines"][label])
        assert reflection == pytest.approx((ohms-100)/(ohms+100)/2,abs=1e-8)


def test_open_does_not_produce_infinity():
    f,m = through()
    m[:]=0
    m[:,0,0]=1
    m[:,1,1]=-1
    summary,charts = solve(f,m,50,70)
    json.dumps([summary,charts], allow_nan=False)
    assert "near" not in charts[0]["lines"]
    assert summary["far_min_ohm"] == pytest.approx(0,abs=1e-6)
    assert any("singularity" in w for w in summary["warnings"])


def test_dc_estimate_and_bandwidth_warning():
    f,m = through()
    summary,_ = solve(f[1:],m[1:],50,10)
    assert any("estimated" in w for w in summary["warnings"])
    assert any("edge" in w for w in summary["warnings"])
    irregular = np.delete(np.arange(len(f)),5)
    summary,_ = solve(f[irregular],m[irregular],50,80)
    assert any("resampled" in w for w in summary["warnings"])


def test_invalid_grids_and_edges():
    f,m = through()
    for grid,data,rise in [
            (f[4:],m[4:],50),(f,m,0),(f,m,np.nan),(f,m,5000),
            (f[:12],m[:12],50),(f,m[:,:2,:2],50),(f[::-1],m,50)]:
        with pytest.raises(ValueError):
            solve(grid,data,50,rise)
