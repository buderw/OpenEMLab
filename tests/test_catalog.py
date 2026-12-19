import csv
import json
from pathlib import Path
from collections import Counter


def test_catalog_coverage():
    root=Path("docs/catalog")
    raw={}
    for prefix,name in zip("HCAXP",["hyperlynx","celsius","ansys","extended","pyansys"]):
        for i,row in enumerate(json.loads((root/(name+".json")).read_text(encoding="utf-8-sig")),1):
            raw[prefix+str(i)]=row
    with (root/"coverage.csv").open(encoding="utf-8-sig") as stream:
        records=list(csv.DictReader(stream))
    assert len(set(x["Capability"] for x in records))==len(records)
    assert Counter(r["Status"] for r in records)=={"Tested":185,"Limited":140,"Gap":140}
    seen=set()
    for r in records:
        ids=r["Source IDs"].split(" | ")
        assert not seen.intersection(ids)
        seen.update(ids)
        assert [raw[i]["source"] for i in ids]==r["Official sources"].split(" | ")
        assert [raw[i]["feature"] for i in ids]==r["Original labels"].split(" | ")
        if r["Status"]!="Gap":
            assert Path(r["Related tests"]).is_file()
    assert set(raw)==seen
