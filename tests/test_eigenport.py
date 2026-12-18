"""Vector waveguide profiles, localized meshing and reduced sweeps."""
import json
from pathlib import Path

import numpy as np
import pytest

from emlab import cutout


def example(name, **options):
    job = json.loads(Path(f"examples/{name}.json").read_text())
    job.update(options)
    return job


def matrix(r):
    return np.array(r["s_real"])+1j*np.array(r["s_imag"])


def test_homogeneous_degenerate_tem_modes():
    job = example("port_control", cells_per_ply=2, port_refinements=1)
    static = cutout.solve(job)
    wave = cutout.solve(dict(job,port_mode="wave"))
    # Two traces and two isolated conducting planes admit three TEM modes.
    for end in wave["ports"][::2]:
        for mode in end["wave_modes"]:
            assert len(mode["effective_indices"])==3
            np.testing.assert_allclose(mode["effective_indices"],np.sqrt(4.1),rtol=1e-7)
            assert max(mode["projection_error"])<1e-7
            assert mode["max_relative_residual"]<1e-7
    np.testing.assert_allclose(matrix(wave),matrix(static),atol=1e-8)


def test_microstrip_vector_modes():
    job = example("wave_port",frequency_workers=2)
    result = cutout.solve(job)
    modes = result["ports"][0]["wave_modes"]
    indices = np.array([row["effective_indices"] for row in modes])
    assert indices.shape==(len(job["frequency_hz"]),2)
    assert np.all((1<indices)&(indices<np.sqrt(4.05)))
    assert np.all(indices[:,0]>indices[:,1])
    assert np.all(indices[-1]>indices[0])
    assert max(modes[-1]["projection_error"])<.01
    s = matrix(result)
    np.testing.assert_allclose(s,s.transpose(0,2,1),atol=1e-8)
    assert np.linalg.svd(s,compute_uv=False).max()<1.000001


def test_recycled_direct_agreement():
    job = example("cutout",mesh_mm=.5,cells_per_ply=1,frequency_hz=np.linspace(2e9,4e9,17).tolist())
    r = cutout.solve(dict(job,factorization="recycled"))
    audit = r["recycling"]
    assert audit["reused_indices"] and audit["direct_indices"]
    assert sorted(audit["reused_indices"]+audit["direct_indices"])==list(range(17))
    assert r["max_relative_residual"]<1e-8
    np.testing.assert_allclose(matrix(r),matrix(cutout.solve(job)),atol=1e-8)
    with pytest.raises(ValueError,match="one worker"):
        cutout.solve(dict(job,factorization="recycled",frequency_workers=2))


def test_reject_incompatible_mesh():
    for settings in [dict(volume_mesher="unknown"),dict(volume_mesher="gmsh"),
                     dict(refine=[dict(bounds_mm=[3,2,4,3],pitch_mm=.2,z_mm=[0,.1])])]:
        with pytest.raises(ValueError,match="gmsh|Gmsh"):
            cutout.solve(example("port_control",**settings))


def test_unstructured_local_refinement():
    gmsh = pytest.importorskip("gmsh",exc_type=ImportError)
    job = example("local_via")
    fine = cutout.solve(job)
    coarse = cutout.solve(dict(job,refine=[]))
    assert fine["mesh"]["tetrahedra"]>coarse["mesh"]["tetrahedra"]
    assert len(fine["mesh"]["barrel_facets"])==2
    assert fine["max_relative_residual"]<1e-7
    assert fine["mesh"]["volume_mesher"]=="gmsh"
    assert np.linalg.svd(matrix(fine),compute_uv=False).max()<1.000001
    job["refine"][0]["z_mm"]=[0,50]
    with pytest.raises(ValueError,match="z_mm"):
        cutout.solve(job)
    assert not gmsh.isInitialized()


def test_recycled_loss_order():
    job = example("foil_loss",frequency_hz=np.linspace(2e9,5e9,9).tolist())
    direct = cutout.solve(job)
    reduced = cutout.solve(dict(job,factorization="recycled"))
    assert reduced["recycling"]["reused_indices"]
    np.testing.assert_allclose(matrix(reduced),matrix(direct),atol=1e-8)
    for key in ("smooth_real","smooth_imag"):
        np.testing.assert_allclose(reduced[key],direct[key],atol=1e-8)
    for a,b in zip(reduced["loss_fractions"],direct["loss_fractions"]):
        assert a==pytest.approx(b,abs=1e-8)


@pytest.mark.parametrize("width,height",[(.01,.002),(.002,.01)])
def test_plate_cutoff(width,height):
    """Exchange the wide axis to exercise TE and longitudinal TM modes."""
    from skfem import MeshTet, Basis, ElementTetN1
    from emlab import portfield,eigenport
    mesh=MeshTet.init_tensor([0.,.001],np.linspace(0,width,21),np.linspace(0,height,21))
    basis=Basis(mesh,ElementTetN1())
    plates=mesh.facets_satisfying(lambda x:np.isclose(x[2],0)|np.isclose(x[2],height))
    free=basis.complement_dofs(basis.get_dofs(facets=plates))
    face=mesh.facets_satisfying(lambda x:np.isclose(x[0],0))
    signal=np.flatnonzero(np.isclose(mesh.p[2],height))
    data=[]
    portfield.project(mesh,basis,free,face,np.zeros(mesh.nelements,int),[dict(er=1.)],[signal],wave=data)
    kc=np.pi/max(width,height)
    for ratio in (.85,1.45):
        modes=eigenport.solve(data[0],kc*ratio,[1.])[2]
        expected = [1.] if ratio<1 else [1.,np.sqrt(1-1/ratio**2)]
        np.testing.assert_allclose(modes["effective_indices"],expected,atol=.001)
        assert modes["max_relative_residual"]<1e-8


def test_wave_recycling_adaptive_diagnostics():
    job=example("wave_port",cells_per_ply=1,mesh_mm=.5,port_refinements=0,
                factorization="recycled",frequency_hz=np.linspace(2e9,3e9,21).tolist(),
                adaptive_sweep=dict(tolerance=.001,max_samples=21))
    r=cutout.solve(job)
    audit=r["recycling"]
    indices=sorted(audit["direct_indices"]+audit["reused_indices"])
    rows=r["ports"][0]["wave_modes"]
    assert [row["frequency_hz"] for row in rows]==[job["frequency_hz"][i] for i in indices]
    assert len(indices)<21
    direct=cutout.solve(dict(example("wave_port"),cells_per_ply=1,mesh_mm=.5,port_refinements=0,
                             frequency_hz=job["frequency_hz"]))
    np.testing.assert_allclose(matrix(r),matrix(direct),atol=.001)


def test_mesh_quality():
    regular=np.array([[0.,0.,0.],[1,0,0],[.5,np.sqrt(3)/2,0],
                      [.5,np.sqrt(3)/6,np.sqrt(2/3)]])
    flat=regular.copy()
    flat[-1,2]*=.001
    xyz=np.vstack([regular,flat])
    cells=np.arange(8).reshape(2,4)
    ratio,stats=cutout._quality(xyz,cells,np.array([0,1]))
    assert ratio[0]==pytest.approx(1.)
    assert 0<stats["minimum"]<.05 and stats["worst_cell"]==1
    _,stats=cutout._quality(xyz,cells,np.array([0,-1]))
    assert stats["minimum"]==pytest.approx(1.)
    xyz[-1,2]=0.
    with pytest.raises(ValueError,match="Degenerate"):
        cutout._quality(xyz,cells,np.array([0,1]))
