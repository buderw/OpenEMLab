import csv
import zlib

import numpy as np
import pytest
import skrf as rf

from benchmarks.history import History,capture,fingerprint,refresh,score


def test_shared_samples_and_phase_wrapping():
    f=np.array([1e9,2e9,3e9])
    s=np.zeros((3,2,2),complex)
    s[:,1,0]=np.exp(1j*np.deg2rad(179))
    n=rf.Network(f=f,s=s,z0=50)
    a=s[::2,:,0].copy()
    a[:,1]*=.5*np.exp(1j*np.deg2rad(3))
    r=score(f[::2],a,n)
    assert r["phase_p95_deg"]==pytest.approx(3)
    assert r["magnitude_p95_dB"]==pytest.approx(6.020599913)
    assert r["grid"]!=score(f[:2],a,n)["grid"]
    with pytest.raises(ValueError,match="exact"):
        score(f[::2]+1,a,n)


def test_snapshots_survive_replacement_and_reimport(tmp_path):
    log=History(tmp_path/"history")
    path=tmp_path/"artifact"
    f=[1e9,2e9]
    s=np.ones((2,2),complex)
    for data in (b"first",b"first",b"second"):
        path.write_bytes(data)
        capture(log,"control","test",path,f,s)
    assert log.export()==2
    rows=log.rows()
    assert rows[0]["sha256"]==fingerprint(b"first")
    assert zlib.decompress(log.db.execute("select evidence from runs where seq=1").fetchone()[0])==b"first"
    log.db.close()
    assert refresh(tmp_path)==2
    with (tmp_path/"history/iterations.csv").open() as stream:
        assert len(list(csv.DictReader(stream)))==2


def test_reject_changed_measurement(tmp_path):
    log=History(tmp_path)
    source=tmp_path/"example"
    source.write_bytes(b"changed")
    with pytest.raises(ValueError,match="Changed VNA"):
        capture(log,"fixture","test",source,[1,2],np.ones((2,2)),(source,fingerprint(b"original")))
    assert not log.rows()
    log.db.close()


def test_empty_export(tmp_path):
    assert refresh(tmp_path)==0
    assert "__HISTORY__" not in (tmp_path/"history/index.html").read_text(encoding="utf8")
