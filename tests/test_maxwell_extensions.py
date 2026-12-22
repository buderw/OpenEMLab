import json
from pathlib import Path

import numpy as np
import pytest
import sexpdata as sx
from emlab import cutout, wave, pml
from emlab.board import Board


def coupon(**kwargs):
    spec=json.loads(Path("examples/cutout.json").read_text())
    spec.update(frequency_hz=[1e9,3e9],mesh_mm=.7,cells_per_ply=1)
    return dict(spec,**kwargs)


def test_edge_order():
    s=json.loads(Path("examples/wave.json").read_text())
    s.update(cells=[2,1,12])
    a=wave.solve(s)
    b=wave.solve(dict(s,element_order=2))
    assert b["max_complex_error"]<a["max_complex_error"]/50
    assert b["max_abs_reflection"]<1e-5
    assert b["energy_error"]<1e-8
    with pytest.raises(ValueError):
        wave.solve(dict(s,element_order=3))


def test_high_order_cutout():
    result=cutout.solve(coupon(element_order=2,port_mode="single"))
    assert result["mesh"]["element_order"]==2 and result["max_relative_residual"]<1e-7
    with pytest.raises(ValueError,match="Second-order"):
        cutout.solve(coupon(element_order=2,port_mode="quasi_tem"))


def test_pec_backed_pml():
    assert max(r["error"] for r in pml.control())<1e-5
    assert min(r["reflection"] for r in pml.control(strength=0))>.9999
    cfg=coupon(port_mode="single",z_pml=dict(depth_mm=1.,strength=2.,cells=3))
    r=cutout.solve(cfg)
    assert r["max_relative_residual"]<1e-7
    with pytest.raises(ValueError,match="z_pml"):
        cutout.solve(dict(cfg,sidewalls="radiation"))


def test_partitioned():
    direct=cutout.solve(coupon())
    split=cutout.solve(coupon(factorization="partitioned"))
    assert len(split["partition_interface_size"])==2
    assert not split["pivot_fallback_indices"]
    for key in ("s_real","s_imag"):
        np.testing.assert_allclose(split[key],direct[key],atol=1e-8)


def test_projected_operator_reuse():
    spec=coupon(frequency_hz=np.linspace(1e9,1.1e9,15).tolist(),sidewalls="radiation")
    direct=cutout.solve(spec)
    reduced=cutout.solve(dict(spec,factorization="projected"))
    stats=reduced["recycling"]
    assert 0<stats["operator_projections"]<len(stats["reused_indices"])
    for key in ("s_real","s_imag"):
        np.testing.assert_allclose(reduced[key],direct[key],atol=1e-7,rtol=0)


def test_vertical_passes():
    row=cutout.solve(coupon(adaptive_mesh=dict(passes=1,vertical_passes=2,vertical_check=True)))
    audit=row["adaptive_mesh"]
    assert len(audit["vertical_history"])==2
    assert len(row["mesh"]["z_planes_mm"])==6
    assert audit["vertical_check"]["tetrahedra"]==2*row["mesh"]["tetrahedra"]
    with pytest.raises(ValueError,match="vertical_passes"):
        cutout.solve(coupon(adaptive_mesh=dict(vertical_passes=-1)))


def test_plated_slot():
    from collections import defaultdict
    board=Board(coupon(),allow_slots=True)
    pad=sx.loads('(pad "1" thru_hole rect (at 0 0 90) (size 2 1) (drill oval 1 .4 (offset .2 0)) (layers "*.Cu") (net 1))')
    fp=sx.loads('(footprint "slot" (at 13 10) (property "Reference" "J1"))')
    parts=defaultdict(list)
    board._pad(fp,pad,{board.net(pad)},parts)
    assert board.barrels[0].bore.bounds==pytest.approx([12.8,9.5,13.2,10.5])
    assert next(iter(parts.values()))[0].centroid.y==pytest.approx(9.8)
    pad.append(sx.loads("(property pad_prop_castellated)"))
    with pytest.raises(ValueError,match="castellated"):
        board._pad(fp,pad,{board.net(pad)},parts)
