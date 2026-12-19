from pathlib import Path
import json
import numpy as np
import pytest
from scipy.special import ndtr
from emlab import linkmargin


def example():
    return json.loads(Path("examples/linkmargin.json").read_text())


def test_gaussian():
    score,error=linkmargin._margin(.5,[],[],.1,ndtr(-2))
    assert score==pytest.approx(20*np.log10(2.5))
    assert error==pytest.approx(ndtr(-5))


def test_single_aggressor():
    score,error=linkmargin._margin(.5,[],[.2],.1,1e-6)
    assert error==pytest.approx((ndtr(-3)+ndtr(-7))/2)
    assert score<linkmargin._margin(.5,[],[],.1,1e-6)[0]


def test_orientation(tmp_path):
    r=linkmargin.solve(example(),tmp_path)
    assert len(r["paths"])==4
    assert (tmp_path/"checks.csv").is_file()
    assert r["paths"][0]["crosstalk_rms_V"]>0
    assert r["paths"][1]["crosstalk_rms_V"]==0
    assert r["checks"][0]["value"]==pytest.approx(-20*np.log10(.83))
    assert r["checks"][2]["value"]==pytest.approx(20*np.log10(.01))
    assert r["violations"]>0
    assert r["paths"][0]["margin_dB"]>r["paths"][2]["margin_dB"]


def test_bad_map():
    spec=example()
    spec["lanes"]["normal"]["aggressors"]=[[1,5]]
    with pytest.raises(ValueError):
        linkmargin.solve(spec)
    del spec["lanes"]["normal"]
    with pytest.raises(ValueError):
        linkmargin.solve(spec)
