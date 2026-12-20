"""Independent reference, two-sided complex errors and frequency resolution."""
import csv
import json
from pathlib import Path

import numpy as np
import pytest
from emlab import portstudy


def example():
    return json.loads(Path("examples/portstudy.json").read_text())


def test_both_controls(tmp_path):
    spec=example()
    result=portstudy.solve(spec,tmp_path)
    control=result["studies"]["control"]
    assert 70<result["reference_impedance_ohm"]<80
    assert control[-1]["reference_error"]["reflection"]<.02
    assert control[-1]["reference_error"]["transmission"]<.02
    assert control[-1]["reference_error"]["delay_ps"]<.5
    assert control[-1]["reference_error"]["reflection"]<control[0]["reference_error"]["reflection"]
    assert all(row["max_reciprocity_error"]<1e-7 for row in control)
    transition=result["studies"]["transition"]
    assert transition[-1]["change"]["conversion"]>.01
    assert "reference_error" not in transition[-1]
    assert all(c["passed"] for c in result["checks"] if "transition" not in c["comparison"])
    assert result["failed_checks"]>0
    html=(tmp_path/"report.html").read_text(encoding="utf8")
    assert "Acceptance checks" in html and 'class="Fail"' in html
    with (tmp_path/"convergence.csv").open() as stream:
        rows=list(csv.DictReader(stream))
    assert len(rows)==6*8*3
    assert sum(bool(r["delay_ps"]) for r in rows)==6*2*2
    assert spec==example()


def test_two_way_error():
    f=np.array([1e9,2e9,4e9])
    a=np.zeros((3,4,4),complex)
    a[:,1,0]=a[:,0,1]=1
    b=a.copy()
    b[:,0,1]=np.exp(-2j*np.pi*f*15e-12)
    b[:,1,1]=.1j
    b[:,2,1]=-.03
    err=portstudy._errors(f,b,a)
    assert err["delay_ps"]==pytest.approx(15)
    assert err["transmission"]==pytest.approx(abs(b[-1,0,1]-1))
    assert err["conversion"]==.03
    assert err["reflection"]==.1
    assert err["worst_complex_hz"]==4e9


@pytest.mark.parametrize("values",[[1,0,1],[1,-1,1]])
def test_delay_rejects_nulls_and_wrap(values):
    with pytest.raises(ValueError,match="delay"):
        portstudy._delay(np.arange(3),np.array(values))


def test_model_change_is_not_refinement():
    s=example()
    s["control"]["levels"][0]["port_mode"]="single"
    with pytest.raises(ValueError,match="mesh controls"):
        portstudy.solve(s)


def test_nonuniform_control():
    s=example()
    s["control"]["board"]=s["transition"]["board"]
    with pytest.raises(ValueError):
        portstudy.solve(s)


def test_diagnostic_preserves_network():
    job=example()["control"]
    job.update(job.pop("levels")[0])
    probe=dict(levels=2,max_relative_change=.01)
    job["port_refinements"]=0
    raw=portstudy.cutout.solve(job)
    audited=portstudy.cutout.solve(dict(job,port_audit=probe))
    for key in ["s_real","s_imag"]:
        np.testing.assert_allclose(raw[key],audited[key],atol=1e-12)
    for side in audited["ports"][::2]:
        info=side["port_audit"]
        assert info["probe_diff_ohm"]>info["selected_diff_ohm"]
        assert info["max_relative_change"]>info["last_relative_change"]
        assert not info["within_tolerance"]
    assert sum("audit exceeded" in msg for msg in audited["warnings"])==2
    job["port_refinements"]=2
    with pytest.raises(ValueError,match="port_audit"):
        portstudy.cutout.solve(dict(job,port_audit=probe))


def test_impedance_audit_resolves_mixed_terminals():
    # Each diagonal is unchanged, while opposite-signed currents see 20% error.
    history=[dict(impedance_ohm=[[100,20],[20,100]],differential_ohm=160),
             dict(impedance_ohm=[[100,0],[0,100]],differential_ohm=200,triangles=4)]
    result=portstudy.cutout._audit_port(history,0,.15)
    assert result["max_relative_change"]==pytest.approx(.2)
    assert not result["within_tolerance"]


def test_anchored_grid_preserves_transverse_trace_edges():
    spec=json.loads(Path("examples/portstudy_anchored.json").read_text())
    t=spec["transition"]
    previous=set()
    for level in t["levels"]:
        *_,xy,tri=portstudy.cutout._geometry(t|level)
        ys=set(np.round(xy[xy[:,0]==xy[:,0].min(),1],6))
        assert previous<=ys and {1.68,1.92,2.48,2.72}<=ys
        assert np.max(np.diff(sorted(ys)))<=level["mesh_mm"]+2e-6
        previous=ys
    with pytest.raises(ValueError,match="anchor_grid"):
        portstudy.cutout._geometry(dict(t,mesh_mm=.5,volume_mesher="gmsh"))
    with pytest.raises(ValueError,match="large_mesh"):
        portstudy.cutout.solve(dict(t,mesh_mm=.5,frequency_workers=2,
                                     frequency_hz=spec["control"]["frequency_hz"]))


def test_require_consecutive_changes():
    s=example()
    del s["transition"]
    s["control"]["required_changes"]=2
    checks=portstudy.solve(s)["checks"]
    assert len([c for c in checks if "control meshes" in c["comparison"]])==8
    for count in (0,True,3):
        s["control"]["required_changes"]=count
        with pytest.raises(ValueError,match="required_changes"):
            portstudy.solve(s)
