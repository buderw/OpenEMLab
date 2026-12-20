import json
from pathlib import Path

import numpy as np
import pytest

from emlab import cutout


def study(**settings):
    spec=json.loads(Path("examples/cutout.json").read_text())
    spec.update(frequency_hz=[3e9,5e9],mesh_mm=.6,bisect_mesh=True,cells_per_ply=1)
    spec.update(settings)
    return spec


def test_conforming_bisection_and_stack():
    spec=study(air_cells=3,max_dielectric_step_mm=.08,large_mesh=True,
               max_free_edges=90000,max_tetrahedra=80000)
    _,_,_,xy,tri=cutout._geometry(spec)
    edges=tri[:,[[0,1],[0,2],[1,2]]].reshape(-1,2)
    unique,counts=np.unique(edges,axis=0,return_counts=True)
    assert np.linalg.norm(xy[unique[:,0]]-xy[unique[:,1]],axis=1).max()<=.60000001
    assert set(counts)=={1,2}
    for a,b in xy[unique[counts==1]]:
        assert np.any((a==b)&((a==xy.min(axis=0))|(a==xy.max(axis=0))))
    r=cutout.solve(spec)
    dz=np.diff(r["mesh"]["z_planes_mm"])
    np.testing.assert_allclose(dz[:3],.2)
    np.testing.assert_allclose(dz[-3:],.2)
    assert max(dz[3:-3])<=.08000001
    assert r["max_relative_residual"]<1e-7
    s=np.array(r["s_real"])+1j*np.array(r["s_imag"])
    np.testing.assert_allclose(s,s.transpose(0,2,1),atol=1e-8)


@pytest.mark.parametrize("settings",[
    {"max_tetrahedra":150001,"large_mesh":True},{"max_tetrahedra":25000},
    {"max_free_edges":160001,"large_mesh":True},{"max_dielectric_step_mm":.0001},
    {"max_dielectric_step_mm":.08,"ply_grading":"cosine"},
    {"anchor_grid":True},{"air_cells":True},{"air_cells":0},{"bisect_mesh":1},
])
def test_refinement_controls(settings):
    with pytest.raises(ValueError):
        cutout.solve(study(**settings))


def test_mesh_budget_before_solve():
    with pytest.raises(cutout.MeshLimitError,match="Requested"):
        cutout.solve(study(max_tetrahedra=10))
