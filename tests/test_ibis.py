from pathlib import Path
import json
import pytest
import numpy as np
from emlab import ibis


def example():
    return json.loads(Path("examples/buffer.json").read_text())


def test_map_and_current_divider(tmp_path):
    result=ibis.solve(example(),tmp_path)
    assert result["mapping"]["1"]["net"]=="DDR_DQ0"
    assert result["mapping"]["2"]["model"]=="GND"
    for name,v,r in [("typ",1.1,40),("min",1.05,50),("max",1.15,100/3)]:
        assert result["corners"][name]["swing_V"]==pytest.approx(v*50/(r+50))
    assert result["min_swing_V"]==pytest.approx(.525)
    assert (tmp_path/"transient.csv").exists()


def test_rc_edge():
    model=ibis.parse(example()["file"])[2]["Driver"]
    for name,m in [("pullup",-1),("pulldown",1)]:
        model[name]=[["0","0"],["1.2",str(m*.03)]]
    t,metrics,w=ibis.simulate(model,0,dict(example(),rise_ps=.0001,fall_ps=.0001,steps=2000))
    tau=3.5/(1/40+1/50)
    assert metrics["rise_10_90_ps"]==pytest.approx(tau*np.log(9),rel=.003)
    np.testing.assert_allclose(w["rise"]+w["fall"],1.1,atol=1e-9)


def test_unsupported(tmp_path):
    with pytest.raises(ValueError):
        ibis.solve(dict(example(),pin="2"))
    with pytest.raises(ValueError):
        ibis.solve(dict(example(),reference="Q7"))
    file=tmp_path/"clamp.ibs"
    file.write_text(Path(example()["file"]).read_text().replace("[End]","[GND Clamp]\n[End]"))
    with pytest.raises(ValueError,match="keyword"):
        ibis.parse(file)
