import json
from pathlib import Path
import meshio
import numpy as np
import pytest
from emlab import prism


def slab():
    return dict(size_mm=[2,4],pitch_mm=1,base_C=20,current_A=2,layers=[
        dict(name="a",thickness_mm=1,slices=2,k_W_mK=50,sigma_S_m=500),
        dict(name="b",thickness_mm=2,slices=3,k_W_mK=100,sigma_S_m=1000)])


def test_two_layer_exact():
    s=slab()
    r=prism.solve(s)
    area=8e-6
    assert r["resistance_ohm"]==pytest.approx((.001/500+.002/1000)/area)
    assert r["joule_W"]==pytest.approx(2)
    assert r["layers"]["b"]["joule_W"]==pytest.approx(1)
    # Uniform volumetric sources, insulated top. Lower layer carries
    # all upper heat plus half its own heat on average.
    assert r["peak_C"]==pytest.approx(20+1.5*.001/(50*area)+.5*.002/(100*area))


def test_wedge_matrix_patch():
    points,cells,_,_=prism._mesh(slab())
    x=points[cells]*1e-3
    K,volume=prism._wedge(x)
    assert volume.sum()==pytest.approx(24e-9)
    np.testing.assert_allclose(K.sum(axis=2),0,atol=1e-16)
    v=x@np.array([1.,2.,3.])
    np.testing.assert_allclose(np.einsum("ni,nij,nj->n",v,K,v),14*volume)


def test_example_outputs_and_conformance(tmp_path):
    s=json.loads(Path("examples/prism.json").read_text())
    result=prism.solve(s,tmp_path)
    mesh=meshio.read(tmp_path/"prism.vtu")
    boundary=meshio.read(tmp_path/"surface.vtu")
    assert len(mesh.cells_dict["wedge"])==result["prisms"]
    assert result["peak_C"]>38 and result["applied_W"]==pytest.approx(1.5)
    assert abs(result["balance_W"])<1e-8
    assert result["layers"]["Carrier"]["volume_mm3"]==pytest.approx(4.8)
    # No internal cracks or surfaces left over from the individual tiles.
    for part in boundary.cells:
        coords=boundary.points[part.data]
        flat=np.ptp(coords,axis=1)==0
        face=(coords[:,0]==0)|np.isclose(coords[:,0],[4,3,.6])
        assert np.all((flat&face).any(axis=1))
    assert len(mesh.points)==len(np.unique(mesh.points,axis=0))


def test_no_path_thermal_only():
    s=slab()
    s["layers"][0]["sigma_S_m"]=0
    with pytest.raises(ValueError,match="path"):
        prism.solve(s)
    s["current_A"]=0
    s["layers"][1]["power_W"]=2
    result=prism.solve(s)
    assert result["resistance_ohm"] is None
    assert result["peak_C"]==pytest.approx(27.5)


def test_via_resistance():
    s=slab()
    s["layers"]=s["layers"][:1]
    s["layers"][0].update(sigma_S_m=0,patches=[
        dict(bounds_mm=[.5,1,1.5,2],sigma_S_m=1e6,k_W_mK=300,pitch_mm=.15)])
    assert prism.solve(s)["resistance_ohm"]==pytest.approx(.001)


@pytest.mark.parametrize("bounds",[[0,0,1,1],[1,1,1,2],[1,1,3,2]])
def test_invalid_patch(bounds):
    s=slab()
    s["layers"][0]["patches"]=[dict(bounds_mm=bounds)]*2
    with pytest.raises(ValueError):
        prism.solve(s)
