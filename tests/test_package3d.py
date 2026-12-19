import json
from pathlib import Path
import numpy as np
import pytest
from emlab import package3d, circuit


def sample():
    return json.loads(Path("examples/package3d.json").read_text())


def test_extraction():
    s=sample()
    w=s["links"]["Wire"]
    w["points_mm"]=[[0,0,.5],[3,4,.5]]
    r=package3d.solve(s)["links"]
    l=r["Wire"]
    assert l["R_ohm"]==pytest.approx(.005*2.44e-8/(np.pi*15e-6**2))
    assert l["L_H"]*l["C_F"]==pytest.approx(.005**2*s["er"]/299792458**2,abs=1e-30)
    assert l["G_S"]/l["C_F"]==pytest.approx(s["conductivity_S_m"]/s["er"]/package3d.EPS)
    z=np.linspace(-.00015,.00015,10001)
    assert r["Ball"]["R_ohm"]==pytest.approx(np.trapezoid(1.4e-7/(np.pi*(.0002**2-z**2)),z))


def test_replay(tmp_path):
    s=sample()
    s["conductivity_S_m"]=0
    r=package3d.solve(s,tmp_path)
    replay=circuit.solve(dict(file=tmp_path/"model.cir",probe=s["probe"],ac=s["ac"]))
    assert replay["peak_ac_V"]==pytest.approx(r["peak_ac_V"])
    assert r["dc_output_V"]==pytest.approx(50/(80+sum(x["R_ohm"] for x in r["links"].values())))
    assert s["links"]["Wire"]["diameter_mm"]==.025
    assert (tmp_path/"sweep.csv").is_file()


@pytest.mark.parametrize("changes",[{"Ball":{"height_mm":.4}},{"Wire":{"points_mm":[[0,0,0],[0,1,1]]}},
                                    {"X":{"diameter_mm":2}},{"Wire":{"nodes":["src","land"]}}])
def test_invalid(changes):
    with pytest.raises(ValueError):
        package3d.solve(dict(sample(),edits=changes))
