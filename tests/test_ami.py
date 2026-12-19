import ctypes as ct
import json
from pathlib import Path
from types import SimpleNamespace

import pytest
from scipy.special import ndtr
from emlab import ami


def example():
    return json.loads(Path("examples/ami.json").read_text())


@pytest.mark.parametrize("tx",["clock_register","controller","dram"])
def test_blocks(tx,tmp_path):
    spec=dict(example(),tx=tx)
    r=ami.solve(spec,tmp_path)
    assert (tmp_path/"impulse.csv").is_file()
    assert (tmp_path/"transient.csv").is_file()
    assert r["errors"]==0
    assert r["max_wave_difference_V"]<1e-12
    assert ami.solve(dict(spec,block_ui=1))["max_wave_difference_V"]<1e-12


def test_identity():
    spec=dict(example(),tx="identity",rx="identity",level_V=.1,channel=[1])
    r=ami.solve(spec)
    assert r["opening_V"]==pytest.approx(.2)
    assert r["estimated_ber"]==pytest.approx(ndtr(-5))
    assert r["sample_delay_ps"]==pytest.approx(78.125)


@pytest.mark.parametrize("getwave",[True,False])
def test_native_callbacks(getwave):
    d=ct.c_double
    l=ct.c_long
    p=ct.POINTER
    text=p(ct.c_char_p)
    calls=[]

    @ct.CFUNCTYPE(l,p(d),l,l,d,d,ct.c_char_p,text,p(ct.c_void_p),text)
    def init(h,n,a,dt,ui,params,out,mem,msg):
        calls.append((params,a,h[0]*dt))
        mem[0]=123
        for i in range(n):
            h[i]*=.5
        return 1

    @ct.CFUNCTYPE(l,p(d),l,p(d),text,ct.c_void_p)
    def wave(w,n,clocks,out,mem):
        calls.append(mem)
        for i in range(n):
            w[i]*=.5
        clocks[0]=-1
        return 1

    @ct.CFUNCTYPE(l,ct.c_void_p)
    def close(mem):
        calls.append(("closed",mem))
        return 1

    lib=SimpleNamespace(AMI_Init=init,AMI_Close=close,AMI_GetWave=wave)
    tx=ami.Native(lib,"(demo)",getwave=getwave)
    spec=dict(example(),channel=[1])
    r=ami.run(spec,tx,ami.FIR("identity"))
    assert r["opening_V"]==pytest.approx(.22)
    assert r["max_wave_difference_V"]<1e-12
    assert calls[0]==(b"(demo)",0,pytest.approx(1.))
    assert calls[-1]==("closed",123)
    assert (123 in calls)==getwave


def test_lifecycle():
    class Bad(ami.FIR):
        def wave(self,x):
            raise ValueError("broken")
        def init(self,h,dt,ui):
            return h
    tx=ami.FIR("controller")
    with pytest.raises(ValueError,match="broken"):
        ami.run(example(),tx,Bad("identity"))
    assert tx.history is None


@pytest.mark.parametrize("settings",[dict(tx="test.dll"),dict(library="demo"),dict(channel=[0]),dict(bits="111")])
def test_invalid(settings):
    with pytest.raises(ValueError):
        ami.solve(dict(example(),**settings))


def test_mapped_channel():
    from emlab import ami
    spec=json.loads(Path("examples/amilink.json").read_text())
    result=ami.solve(spec)
    assert result["network"]["fitted_delay_ps"]==pytest.approx(100,abs=.01)
    assert result["network"]["guard_ps"]==pytest.approx(625)
    assert result["max_wave_difference_V"]<1e-12
    assert result["errors"]==0
    spec["channel"]["order"]=[1,1,3,4]
    with pytest.raises(ValueError):
        ami.solve(spec)
