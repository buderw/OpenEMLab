import json
from pathlib import Path

import numpy as np
import pytest
import sexpdata as sx

from benchmarks.teray_filter import register
from emlab import cutout,pair
from emlab.board import _pad_shape


def test_polygon_pad():
    text="""(pad "1" connect custom (size 1 1) (options (anchor rect))
             (primitives (gr_poly (pts (xy 0 0) (xy 2 0) (xy 2 0.5) (xy 0 0.5))
              (width 0) (fill yes))))"""
    assert _pad_shape(sx.loads(text)).area==pytest.approx(1.75)
    for change in (text.replace("width 0","width 0.1"),text.replace("yes","no"),
                   text.replace("gr_poly","gr_arc")):
        with pytest.raises(ValueError):
            _pad_shape(sx.loads(change))


def test_rail_fields():
    spec=dict(height_mm=.3,width_mm=.4,gap_mm=2,thickness_mm=.035,
              length_mm=10,er=4,frequency_hz=[1e9,2e9],cells_per_height=10)
    baseline=pair.solve(spec)
    rails=pair.solve(dict(spec,ground_clearance_mm=.12))
    assert rails["impedance_diff_ohm"]<baseline["impedance_diff_ohm"]
    for mode in rails["modes"].values():
        factors=mode["face_factor_per_m"]
        assert factors["rail"]>0
        assert factors["rail"]+factors["plane_lower"]==pytest.approx(mode["ground_surface_factor_per_m"])
    with pytest.raises(ValueError,match="clearance"):
        pair.solve(dict(spec,ground_clearance_mm=1.))


def test_isolated_two_port_requires_explicit_gap(tmp_path):
    spec=json.loads(Path("examples/cutout.json").read_text())
    text=Path(spec["board"]).read_text()
    path=tmp_path/"split.kicad_pcb"
    text="\n".join(row for row in text.splitlines() if "segment" not in row or "(net 1)" in row)
    path.write_text(text)
    spec.update(board=str(path),nets=["DP+"],frequency_hz=[2e9,4e9])
    with pytest.raises(ValueError,match="Disconnected"):
        cutout.solve(dict(spec,dc_isolated_ports=True),bus=True)
    path.write_text(text.replace("(end 60 10)","(end 13.9 10)",1).replace("(end 60 10)","(end 14.3 10)"))
    with pytest.raises(ValueError,match="Disconnected"):
        cutout.solve(spec,bus=True)
    result=cutout.solve(dict(spec,dc_isolated_ports=True),bus=True)
    s=np.array(result["s_real"])+1j*np.array(result["s_imag"])
    assert s.shape==(2,2,2)
    np.testing.assert_allclose(s[:,0,1],s[:,1,0],atol=1e-8)
    assert np.max(np.linalg.norm(s,2,axis=(1,2)))<=1.000001


def test_drill_mismatch():
    vias=np.array([[2.,3.],[2.,4.],[4.,5.]])
    np.testing.assert_allclose(register(vias,vias[::-1]+1)[0],[1,1])
    with pytest.raises(ValueError):
        register(vias,vias[[0,1,1]])
