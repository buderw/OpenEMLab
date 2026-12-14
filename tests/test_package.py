from pathlib import Path
import csv
import json
import math
import numpy as np
import pytest
from emlab import package, heatnet


def example():
    return json.loads(Path("examples/package.json").read_text())


def slab():
    return dict(ambient_C=20,top_h_W_m2K=500,x_mm=[0,10],y_mm=[0,10],
        materials={"A":dict(k_W_mK=10,density_kg_m3=2000,cp_J_kgK=1000)},
        layers=[dict(name="Core",material="A",thickness_mm=2)],
        modes=[dict(name="test",power_W={"Core":2})])


def test_slab():
    r=package.solve(slab())
    # Half the thickness from the source centroid to the top surface plus convection.
    assert r["transfer_K_W"]["Core"]["Core"]==pytest.approx((.001/10+1/500)/1e-4)
    assert r["peak_C"]==pytest.approx(62)
    assert r["mass_g"]==pytest.approx(.4)


def test_layer_contacts_and_reciprocity():
    s=slab()
    s["layers"].append(dict(name="Attach",thickness_mm=1,material="A"))
    s["layers"].append(dict(name="Die",thickness_mm=3,material="A"))
    r=package.solve(s)
    assert r["transfer_K_W"]["Core"]["Core"]==pytest.approx(25)
    assert r["transfer_K_W"]["Core"]["Die"]==pytest.approx(21.5)
    assert r["transfer_K_W"]["Die"]["Core"]==pytest.approx(21.5)
    assert r["peak_C"]==pytest.approx(70)


def test_replay_and_metal_fractions(tmp_path):
    s=example()
    result=package.solve(s,tmp_path)
    assert result["bump_count"]==64
    t={tile["name"]:tile for tile in result["tiles"]}
    board=t["PCB_2_1"]
    fraction=.035*(1+2*.22/8)/.22
    assert board["metal_fraction"]==pytest.approx(fraction)
    assert board["kxy_W_mK"]==pytest.approx(.35*(1-fraction)+390*fraction)
    assert board["kz_W_mK"]==pytest.approx(1/((1-fraction)/.35+fraction/390))
    solder=t["Array_2_1"]
    assert solder["metal_fraction"]==pytest.approx(math.pi*.21**2)
    assert solder["kz_W_mK"]>solder["kxy_W_mK"]
    assert result["wire_mass_g"]==pytest.approx(16*math.pi*.015**2*11*8960e-6)
    assert result["max_balance_error_W"]<1e-9
    r=np.array([list(v.values()) for v in result["transfer_K_W"].values()])
    np.testing.assert_allclose(r,r.T,rtol=1e-10)
    replay=heatnet.solve(json.loads((tmp_path/"heatnet.json").read_text()))
    assert replay["peak_C"]==pytest.approx(result["peak_C"])
    assert replay["peak_C"]==pytest.approx(108.01049,rel=1e-6)
    with (tmp_path/"interconnects.csv").open() as stream:
        assert len(list(csv.DictReader(stream)))==65
    with (tmp_path/"stackup.csv").open() as stream:
        assert len(list(csv.DictReader(stream)))==19
    assert "Package thermal extraction" in (tmp_path/"report.html").read_text()
    assert len(replay["assumptions"]["nodes"])==19


def test_capacitance_and_transient():
    s=slab()
    s["dt_s"]=1
    s["modes"][0]["duration_s"]=1
    r=package.solve(s)
    assert r["peak_C"]==pytest.approx(20+2/(.4+1/21))
    assert r["transfer_K_W"]["Core"]["Core"]==pytest.approx(21)


def test_trace_area_and_mass_conserve_under_refinement():
    s=example()
    del s["wires"]
    s["layers"]=s["layers"][:1]
    s["modes"]=[{"name":"test","power_W":{"PCB":.5}}]
    a=package.solve(s)
    s.update(x_mm=[5,115],y_mm=[5,15])
    b=package.solve(s)
    assert a["mass_g"]==pytest.approx(b["mass_g"],rel=1e-9)
    assert sum(v["mass_g"] for v in a["tiles"])==pytest.approx(a["mass_g"])


@pytest.mark.parametrize("override",[
    {"count":[0,1]}, {"diameter_mm":1.1}, {"pitch_mm":[2,2]}, {"origin_mm":[-1,4]}
])
def test_bad_bumps(override):
    s=example()
    s["layers"][1]["bumps"].update(override)
    with pytest.raises(ValueError):
        package.solve(s)


def test_invalid_cases():
    s=slab()
    with pytest.raises(ValueError,match="cooling"):
        package.solve(dict(s,top_h_W_m2K=0))
    s["layers"][0]["extent"]=[1,0,0,1]
    with pytest.raises(ValueError,match="extent"):
        package.solve(s)
    s=example()
    s["wires"][0]["length_mm"]=.01
    with pytest.raises(ValueError,match="shorter"):
        package.solve(s)
