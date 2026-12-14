import json
from pathlib import Path
import meshio
import numpy as np
import pytest
from emlab import planes


def coupon(**opts):
    return dict(json.loads(Path("examples/planes.json").read_text()),**opts)


def test_rectangular_cavity(tmp_path):
    spec=coupon(points=9,shunts=[],start_hz=1e5)
    result=planes.solve(spec,tmp_path)
    assert result["interplane_pF"]==pytest.approx(8.85418782e-12*4.2*.08*.05/.00015*1e12)
    assert result["loop_pH_per_square"]==pytest.approx(4e-7*np.pi*.00015*1e12)
    velocity=299792458/np.sqrt(4.2)
    modes=sorted(velocity/2*np.hypot(i/.08,j/.05) for i,j in np.ndindex(6,6) if i+j)
    np.testing.assert_allclose(result["bare_modes_Hz"],modes[:6],rtol=.01)
    z=np.loadtxt(tmp_path/"sweep.csv",delimiter=",",skiprows=1)
    np.testing.assert_allclose(z[:,3:5],z[:,5:7],atol=1e-9)
    expected=1/(2j*np.pi*1e5*result["interplane_pF"]*1e-12*(1-.018j))
    assert z[0,1]+1j*z[0,2]==pytest.approx(expected,rel=.0001)
    mesh=meshio.read(tmp_path/"plane.vtu")
    assert "mode_6" in mesh.point_data
    assert np.isfinite(mesh.cell_data["J_real_A_m"][0]).all()


def test_plane_phase_and_shunt(tmp_path):
    spec=coupon(points=7)
    spec["ports"][1].update(current_A=1,phase_deg=180)
    a=planes.solve(spec,tmp_path)
    assert a["residual"]<1e-7
    assert a["peak_sheet_A_m"]>0
    assert a["peak_drive_ohm"]!=pytest.approx(planes.solve(dict(spec,shunts=[]))["peak_drive_ohm"])
    spec["ports"][1]["xy_mm"]=[81,0]
    with pytest.raises(ValueError,match="outside"):
        planes.solve(spec)
