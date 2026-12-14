import json
from pathlib import Path
import pytest
from emlab import campaign


def test_reuse_and_dependency_change(tmp_path):
    spec=json.loads(Path("examples/campaign.json").read_text())
    spec["workers"]=2
    src=tmp_path/"data.s8p"
    src.write_bytes(Path(spec["base"]["file"]).read_bytes())
    spec["base"]["file"]=str(src)
    spec["variants"].append(dict(name="Replica",parent="Pair B"))
    result=campaign.solve(spec,tmp_path)
    assert result["variants"]==4 and result["unique_solves"]==3 and result["cached"]==0
    assert result["results"]["Replica"]["key"]==result["results"]["Pair B"]["key"]
    assert campaign.solve(spec,tmp_path)["cached"]==3
    cached=next((tmp_path/"cache").glob("*.npz"))
    cached.write_bytes(b"damaged")
    assert campaign.solve(spec,tmp_path)["cached"]==2
    src.write_bytes(b"! revised\n"+src.read_bytes())
    assert campaign.solve(spec,tmp_path)["cached"]==0
    assert len((tmp_path/"variants.csv").read_text().splitlines())==5


def test_route_inheritance(tmp_path):
    spec=dict(study="route",base=json.loads(Path("examples/board_pair.json").read_text()),
              variants=[dict(name="Nominal"),dict(name="Low Dk",parent="Nominal",settings={"er":3.5})])
    result=campaign.solve(spec,tmp_path)
    assert result["unique_solves"]==2
    spec["variants"][0]["parent"]="Low Dk"
    with pytest.raises(ValueError,match="parent"):
        campaign.solve(spec,tmp_path)
