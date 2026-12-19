from pathlib import Path
from types import SimpleNamespace
import json
import pytest
from emlab import granta,pair


def client():
    def point(value,unit):
        return SimpleNamespace(value=value,unit=unit)
    records={"laminate":SimpleNamespace(attributes={"Dk":point(4,None),"Df":point(.8,"%")}),
             "metal":SimpleNamespace(attributes={"Sigma":point(50,"MS/m")})}
    db=SimpleNamespace(get_record_by_id=lambda hguid:records[hguid])
    return SimpleNamespace(get_db=lambda db_key:{"test":db}[db_key])


def test_pair():
    spec=json.loads(Path("examples/pair.json").read_text())
    result=granta.pair_input(client(),spec,dict(db_key="test",hguid="laminate",dk="Dk",df="Df"),
                             dict(db_key="test",hguid="metal",conductivity="Sigma"))
    assert result["er"]==4 and result["tan_delta"]==pytest.approx(.008)
    assert result["rho_ohm_m"]==pytest.approx(2e-8,abs=1e-17)
    assert spec["er"]!=4
    assert pair.solve(dict(result,points=11,cells_per_height=8))["impedance_diff_ohm"]>0
    json.dumps(result,allow_nan=False)


@pytest.mark.parametrize("val,unit",[(None,None),([1,2],None),(.1,"Hz"),(-1,None)])
def test_invalid(val,unit):
    session=client()
    a=session.get_db("test").get_record_by_id("laminate").attributes["Df"]
    a.value,a.unit=val,unit
    with pytest.raises(ValueError):
        granta.dielectric(session,"test","laminate",dk="Dk",df="Df")
