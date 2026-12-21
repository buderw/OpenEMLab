from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pytest
import skrf as rf

from benchmarks import aisler_vna as sma, teray_vna as filters


def test_reversed_launch_against_skrf():
    f=np.array([1e9,2e9])
    a=rf.Network(f=f,s=np.array([[[.11,.71],[.71,-.23]]]*2),z0=50)
    line=rf.Network(f=f,s=np.array([[[.04,t],[t,.04]] for t in (.9,-.8j)]),z0=50)
    expected=a ** line ** a.flipped()
    np.testing.assert_allclose(sma.assemble(a.s,line.s),expected.s,atol=1e-12)


def test_corrupt_cache_rejected(tmp_path):
    (tmp_path/Path(sma.PCB).name).write_bytes(b"changed")
    with pytest.raises(ValueError,match="Unexpected input"):
        sma.fetch(tmp_path,sma.PCB)
    with pytest.raises(ValueError,match="Changed benchmark"):
        filters.checked(tmp_path,sma.PCB,sha256(b"original").hexdigest())


def test_filter_layers_and_peak(tmp_path):
    (tmp_path/"board.PcbDoc").write_bytes(bytes.fromhex("d0cf11e0a1b11ae1"))
    archive=tmp_path/"GERBER_case.zip"
    with ZipFile(archive,"w") as z:
        for ext in ("GTL","G1","GBL"):
            z.writestr("board."+ext,"")
    with pytest.raises(ValueError,match="Incomplete"):
        filters.inspect(tmp_path,"vna","board","case")
    with ZipFile(archive,"a") as z:
        z.writestr("board.G2","")
    f=np.linspace(1e7,18e9,2001)
    s=np.full((len(f),2,2),.1+0j)
    s[123,1,0]=.5j
    rf.Network(f=f,s=s,z0=50).write_touchstone(str(tmp_path/"vna"),form="ri")
    data,_=filters.inspect(tmp_path,"vna","board","case")
    assert data["peak_Hz"]==f[123]
    assert data["peak_S21_dB"]==pytest.approx(20*np.log10(.5))
