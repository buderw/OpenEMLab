import json
from pathlib import Path
import pytest
from emlab.pair import solve


def test_synthesis():
    spec=json.loads(Path("examples/synthesis.json").read_text())
    result=solve(spec)
    assert result["impedance_diff_ohm"]==pytest.approx(100,abs=.05)
    assert .09<result["synthesis"]["width_mm"]<.28
    spec["synthesize"]["target_ohm"]=500
    with pytest.raises(ValueError,match="outside"):
        solve(spec)
