import csv
import json
import os
from pathlib import Path

import numpy as np
import pytest
import skrf as rf

from emlab import bus, cutout, gpu
from emlab.__main__ import run, arguments


def example(name):
    return json.loads(Path(f"examples/{name}.json").read_text())


def test_byte(tmp_path):
    run(arguments(["bus","examples/bus_byte.json","-o",str(tmp_path)]))
    full = rf.Network(str(tmp_path/"bus.s22p"))
    assert full.s.shape==(120,22,22)
    assert full.port_names[8:11]==["near_DQS_P","near_DQS_N","near_DM"]
    rows = list(csv.DictReader((tmp_path/"sweep.csv").open()))
    assert len(rows)==120*10*2
    t = np.eye(11)[:10].copy()
    t[8,8:10] = [1/np.sqrt(2),-1/np.sqrt(2)]
    t[9] = np.eye(11)[10]
    for k,offset in ((0,0),(1200,11)):
        h = full.s[0,11-offset:22-offset,offset:offset+11]
        s = t@h@t.T
        row = rows[k+8*120]
        assert float(row["S_through_dB"])==pytest.approx(20*np.log10(abs(s[8,8])))
        assert float(row["PSFEXT_dB"])==pytest.approx(20*np.log10(np.linalg.norm(np.delete(s[8],8))))
        c = (h[8]+h[9])@t[8]/np.sqrt(2)
        assert float(row["SCD_through_dB"])==pytest.approx(20*np.log10(abs(c)))
    # Import the odd-conductor bus, then cascade it with itself.
    block = dict(type="touchstone",file=str(tmp_path/"bus.s22p"),order=list(range(1,23)))
    target = tmp_path/"joined"
    target.mkdir()
    bus.solve(dict(example("bus_byte"),sections=[block,block]),target)
    np.testing.assert_allclose(rf.Network(str(target/"bus.s22p")).s,(full**full).s,atol=1e-12)


def test_signals(tmp_path):
    for invalid in ([["P","N"],["P"]],[[]],[["one"]],[["x","y","z"]]):
        with pytest.raises(ValueError):
            bus.conductors(dict(signals=invalid))
    model = dict(example("bus_byte"),signals=[["A"],["B"],["C"]],points=3)
    bus.solve(model,tmp_path)
    assert rf.Network(str(tmp_path/"bus.s6p")).s.shape==(3,6,6)
    path = tmp_path/"study.json"
    model["sections"]=[dict(type="touchstone",file=str(tmp_path/"bus.s6p"),order=list(range(1,7)))]
    path.write_text(json.dumps(model))
    with pytest.raises(ValueError,match="preserve inputs"):
        run(arguments(["bus",str(path),"-o",str(tmp_path)]))


@pytest.mark.parametrize("bad",["memory","numerical"])
def test_cuda_fallback(monkeypatch,bad):
    spec = example("cutout")
    spec["frequency_hz"] = [1e9,2e9]
    def fail(self,a,b):
        if bad=="memory":
            raise MemoryError("test allocation")
        return np.zeros_like(b),1
    monkeypatch.setattr(gpu.Direct,"solve",fail)
    result = cutout.solve(dict(spec,backend="auto"))
    assert result["acceleration"]["cpu_indices"]==[0,1]
    assert len(result["acceleration"]["fallback"])==1
    np.testing.assert_allclose(result["s_real"],cutout.solve(spec)["s_real"])
    with pytest.raises(ValueError,match="CUDA solve failed"):
        cutout.solve(dict(spec,backend="cuda"))


@pytest.mark.skipif(os.getenv("EMLAB_TEST_CUDA")!="1",reason="Optional cuDSS comparison")
def test_direct_gpu(tmp_path):
    spec = example("bus_vias")
    spec["points"]=3
    matrices = []
    for device in ("cpu","cuda"):
        spec["sections"][0]["backend"]=device
        result = bus.solve(spec,tmp_path)
        matrices.append(rf.Network(str(tmp_path/"bus.s12p")).s)
    info = result["sections"][0]["acceleration"]
    assert info["cuda_indices"]==[0,1,2] and info["symbolic_plans"]==1
    np.testing.assert_allclose(*matrices,atol=1e-8,rtol=1e-8)
