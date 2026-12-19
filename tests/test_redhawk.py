import json
from pathlib import Path
from types import SimpleNamespace
import pytest
from emlab import powerchain,redhawk


def test_domain():
    domain=powerchain.solve(json.loads(Path("examples/powerchain.json").read_text()))["rails"]["Core"]
    db=SimpleNamespace(create_design_view=lambda **opts:opts)
    helpers=SimpleNamespace(get_pgimpact_histograms=lambda **kw:kw["view"])
    client=SimpleNamespace(open_db=lambda name:db,Instance=lambda name:"inst/"+name,
                           voltage_impact=SimpleNamespace(helpers=helpers))
    _,view=redhawk.open_design(client,"fixture",design_options={"stub":{"inst/core":.94}})
    result=redhawk.compare(client,view,domain,{"CPU":["core"]},lambda v,k:v["stub"][k])
    assert result["max_abs_delta_V"]==pytest.approx(.03)
    assert redhawk.voltage_impact(client,view=view)==view
    with pytest.raises(ValueError):
        redhawk.compare(client,view,domain,{"unmapped":["core"]},lambda v,k:0)
    with pytest.raises(ValueError):
        redhawk.compare(client,view,domain,{"CPU":["core"]},lambda v,k:float("nan"))
