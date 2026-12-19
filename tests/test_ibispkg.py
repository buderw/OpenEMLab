from pathlib import Path
import json
import numpy as np
import pytest
from emlab import ibispkg, package3d


def example():
    return json.loads(Path("examples/ibispkg.json").read_text())


def test_format(tmp_path):
    spec=example()
    result=ibispkg.solve(spec,tmp_path)
    lines=(tmp_path/"package.pkg").read_text().splitlines()
    assert max(map(len,lines))<=80
    assert lines[-3:]==["[End Model Data]","[End Package Model]","[End]"]
    i=lines.index("[Pin Numbers]")
    assert lines[i+1:i+4]==["A1","B1","C1"]
    expected=sum(package3d._extract(e,spec["er"],0)["R_ohm"] for e in spec["pins"][0]["path"])
    assert result["paths"][0]["R_ohm"]==pytest.approx(expected)
    for k in ("Resistance","Inductance","Capacitance"):
        i=lines.index(f"[{k} Matrix] Full_matrix")
        for j in range(3):
            assert lines[i+1+j*2]==f"[Row] {j+1}"
            assert len(lines[i+2+j*2].split())==3-j
    c=np.array(result["capacitance_F"])
    np.testing.assert_allclose(c.sum(axis=1),[p["C_F"] for p in result["paths"]],rtol=1e-10)
    assert np.min(np.linalg.eigvalsh(c))>0
    assert float(lines[i+2].split()[1])==-2e-14


@pytest.mark.parametrize("pin",["a1","abcdef","a\n"])
def test_bad_map(pin):
    spec=example()
    spec["pins"][2]["pin"]=pin
    with pytest.raises(ValueError):
        ibispkg.solve(spec)
