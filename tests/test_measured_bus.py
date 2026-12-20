import json
from pathlib import Path

import numpy as np
import pytest

from benchmarks.lpddr5_bus import solve_network, signal
from benchmarks.open_meanders import metrics
from emlab import cutout


def test_open_trace(tmp_path):
    spec=json.loads(Path("examples/cutout.json").read_text())
    source=Path(spec["board"]).read_text()
    pcb=tmp_path/"open.kicad_pcb"
    pcb.write_text("\n".join(line for line in source.splitlines()
                    if not ("segment" in line and "110" in line)).replace("(end 60 10)","(end 15 10)"))
    spec.update(board=str(pcb),nets=["DP+"],frequency_hz=[2e9,4e9],tan_delta=0)
    result=cutout.solve(spec,tmp_path,open_end=True)
    gamma=np.array(result["s_real"])+1j*np.array(result["s_imag"])
    assert gamma.shape==(2,1,1)
    np.testing.assert_allclose(abs(gamma),1,atol=1e-7)
    assert len(result["ports"])==1 and result["ports"][0]["end"]=="near"
    with pytest.raises(ValueError,match="inside the window"):
        cutout.solve(dict(spec,bounds_mm=[12,9.11,14,11.31]),open_end=True)


def test_ddr_signals():
    assert signal("/LPDDR5/LPDDR5_A.DMI0")==signal("/SODIMM/LPDDR5_IN_A.DMI0")=="A.DMI0"
    assert signal("/SODIMM/~{RESET}")=="RESET"
    assert signal("GND") is None


def test_passive_branch_and_matched_line():
    g=np.array([.001+.1j,.002+.2j])
    lines={("F",.1):(np.full(2,50.),g)}
    edges=[("a","b",2.,"F",.1)]
    net=solve_network(["a","b"],edges,[],lines)
    np.testing.assert_allclose(net[:,0,1],np.exp(-2*g),atol=1e-12)
    np.testing.assert_allclose(net[:,0,0],0,atol=1e-12)
    branch=solve_network(["a","b","c"],edges,[("b","c",100.),("b",None,100.)],lines)
    # Junction load is 50 || 100 || 150 ohms. The output divider is 1/3.
    np.testing.assert_allclose(branch[:,2,0],np.exp(-2*g)*(4/17),atol=1e-12)
    with pytest.raises(ValueError,match="Disconnected"):
        solve_network(["a","b","c"],edges,[],lines)


def test_phase_error_wrap_and_no_clipping():
    a,b=np.exp(1j*np.radians([179,-179]))*1.1
    result=metrics(np.array([a]),np.array([b]))
    assert result["mean_phase_error_deg"]==pytest.approx(2.)
    assert result["mean_complex_error"]==pytest.approx(abs(a-b))
