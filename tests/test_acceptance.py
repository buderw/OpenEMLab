import numpy as np
import pytest

from emlab import acceptance as si, bankio

f=np.arange(1,12)*1e9


def test_transmission_delay_and_floor():
    r=np.ones_like(f,dtype=complex)
    rows=si.transmission(f,r*np.exp(-2j*np.pi*f*3e-12),r)
    assert rows[-1]["value"]==pytest.approx(3)
    assert rows[-1]["status"]=="FAIL"
    r[1]=.05
    rows=si.transmission(f,r,r,floor_db=-30)
    assert rows[0]["value"]==1 and rows[0]["status"]=="FAIL"
    assert all("delay" not in row["metric"] for row in rows)


def test_reflection_and_bad_inputs():
    r=np.zeros(len(f))
    x=r.copy()
    x[4]=.11
    rms,peak=si.reflection(f,x,r)
    assert rms["status"]=="PASS" and peak["status"]=="FAIL"
    assert peak["peak_hz"]==f[4]
    for invalid in (x[:-1],x+np.nan):
        with pytest.raises(ValueError):
            si.reflection(f,invalid,r)
    with pytest.raises(ValueError):
        si.reflection(f[::-1],x,r)


def test_integrity_and_convergence():
    s=np.zeros((len(f),2,2),complex)
    s[:,0,1]=s[:,1,0]=1
    assert all(r["status"]=="PASS" for r in si.integrity(f,s,1e-8))
    b=s.copy()
    b[:,0,1]=1.1
    assert all(r["status"]=="FAIL" for r in si.integrity(f,b,2e-8))
    assert any(r["status"]=="FAIL" for r in si.convergence(f,s,b))


def test_export_port_identity(tmp_path):
    pytest.importorskip("skrf")
    from benchmarks.lpddr5_bus import roundtrip
    path=tmp_path/"test.s4p"
    names=list("abcd")
    matrix=np.zeros((len(f),4,4),complex)
    matrix[:,0,1]=.12+.7j
    bankio.write(path,f,matrix,50,names=names)
    assert roundtrip(path,f,matrix,names)["max_error"]==0
    with pytest.raises(ValueError):
        roundtrip(path,f,matrix,names[::-1])
    with pytest.raises(ValueError):
        roundtrip(path,f,matrix.swapaxes(1,2),names)


def test_missing_data_blocks(tmp_path):
    pytest.importorskip("skrf")
    from benchmarks.acceptance import score
    result=score(tmp_path)
    assert result["release"]=="BLOCKED" and result["missing"] and not result["checks"]
    assert (tmp_path/"acceptance/report.html").exists()


def test_shunt_stub_quarter_wave():
    pytest.importorskip("skrf")
    from benchmarks.stepped_holdout import stub_s11
    g=np.array([1j*np.pi/2])
    assert stub_s11(g,50,0,.3,1,False)[0]==pytest.approx(-1)
    assert stub_s11(g,50,0,.3,1,True)[0]==pytest.approx(0)
