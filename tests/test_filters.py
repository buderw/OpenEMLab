import json
from pathlib import Path
import numpy as np
import pytest
from scipy import signal
from emlab import circuit,filters


def demo():
    return json.loads(Path("examples/filters.json").read_text())


@pytest.mark.parametrize("n",[1,2,3,4,7,10])
def test_butterworth_and_sampled_cutoffs(n,tmp_path):
    spec=dict(demo(),order=n)
    r=filters.solve(spec,tmp_path)
    assert r["prototype_magnitude_error"]<1e-12
    for name in ("passive","digital","switched"):
        assert r[name+"_cutoff_dB"]==pytest.approx(-10*np.log10(2))
    # Check the passive deck using independent modified nodal analysis.
    f=spec["cutoff_hz"]
    root=tmp_path/"check"
    circuit.solve(dict(file=str(tmp_path/"passive.cir"),probe=[f"n{(n+1)//2}","0"],
                       ac=dict(start_hz=f/10,stop_hz=f*10,points=61)),root)
    hz,_,_,magnitude,*_=np.loadtxt(root/"sweep.csv",delimiter=",",skiprows=1).T
    np.testing.assert_allclose(magnitude,1/np.sqrt(1+(hz/f)**(2*n)),atol=1e-10)
    # Check a long zero-padded impulse response at the exported sample frequency.
    digital=json.loads((tmp_path/"digital.json").read_text())
    impulse=np.zeros(10000)
    impulse[0]=1
    transfer=np.fft.rfft(signal.sosfilt(np.array(digital["sos"]),impulse))
    assert abs(transfer[500])==pytest.approx(1/np.sqrt(2),rel=1e-8)


def test_switched_sampling_and_active_kcl(tmp_path):
    spec=demo()
    result=filters.solve(spec,tmp_path)
    cap=result["switched_capacitors"]
    # Direct charge sharing, one update per clock.
    samples=[]
    held=0
    for t in np.arange(1000):
        vin=np.sin(2*np.pi*t/20)
        held=(held*cap["hold_f"]+vin*cap["flying_f"])/(cap["hold_f"]+cap["flying_f"])
        samples.append(held)
    assert np.std(samples[-400:])==pytest.approx(.5)
    assert ".model phase SW" in (tmp_path/"switched.cir").read_text()
    assert "E2b" in (tmp_path/"active.cir").read_text()
    # Nodal equations for each finite-bandwidth stage at cutoff.
    s=2j*np.pi*spec["cutoff_hz"]
    gain=1e5/(1+s*1e5/(2*np.pi*spec["gbw_hz"]))
    vin=1
    for stage in result["active_stages"]:
        g=1/stage["r_ohm"]
        yf,yg=s*stage["feedback_f"],s*stage["ground_f"]
        matrix=[[2*g+yf,-g,-yf],[-g,g+yg,0],[0,-gain,1+gain]]
        vin=np.linalg.solve(matrix,[vin*g,0,0])[2]
    assert result["active_cutoff_dB"]==pytest.approx(20*np.log10(abs(vin)))


@pytest.mark.parametrize("rs,rl",[(10,270),(80,20),(50,50)])
@pytest.mark.parametrize("topology",["lowpass","highpass"])
def test_matching(rs,rl,topology,tmp_path):
    spec=demo()
    spec["match"].update(source_ohm=rs,load_ohm=rl,topology=topology)
    data=filters.solve(spec,tmp_path)
    assert data["match_reflection"]<1e-12
    fm=spec["match"]["frequency_hz"]
    root=tmp_path/"check"
    circuit.solve(dict(file=str(tmp_path/"matching.cir"),probe=["n1" if rs!=rl else "n0","0"],
                       ac=dict(start_hz=fm/10,stop_hz=fm*10,points=11)),root)
    sweep=np.loadtxt(root/"sweep.csv",delimiter=",",skiprows=1)
    assert sweep[5,3]==pytest.approx(np.sqrt(rl/rs),rel=1e-9)


@pytest.mark.parametrize("change",[{"order":0},{"order":1.5},{"sample_hz":1e6},
                                   {"hold_f":-1},{"reference_ohm":0},{"mode":"invalid"}])
def test_validation(change):
    with pytest.raises(ValueError):
        filters.solve(dict(demo(),**change))
