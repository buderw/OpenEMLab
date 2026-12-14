"""Hardware delay search checked against independent replays of the timing model."""
from copy import deepcopy
from itertools import product
import json

import numpy as np
import pytest

from emlab.timing import evaluate


def axis(start=0,stop=0,pitch=1):
    return dict(min_tap=start,max_tap=stop,tap_ps=pitch)


def lane():
    return dict(rate_mtps=6400,rise_ps=32,samples_per_ui=64,prbs_order=5,
                setup_ps=17,hold_ps=12,uncertainty_ps=4,min_abs_level=.25,
                training_ps=2.2,strobe=dict(delay_ps=350),
                data={"a":dict(delay_ps=273.3,deskew_ps=-1.5),
                      "b":dict(delay_ps=413.7,deskew_ps=1)},
                auto_train=dict(strobe=axis(-1,1,3.7),data=axis(-2,2,16.6)))


def sample_margin(spec):
    return evaluate(spec)[0]["phase_sweep"]["margin_ps"][spec["samples_per_ui"]]


def test_search_matches_exhaustive_replay():
    spec = lane()
    original = deepcopy(spec)
    result,eyes = evaluate(spec)
    training = result["training"]
    assert spec==original
    json.dumps(result,allow_nan=False)
    del spec["auto_train"]
    assert training["initial_margin_ps"]==sample_margin(spec)<0
    assert training["feasible"] and result["within_budget"]
    # Enumerate all combinations, exercising fractional pitches, asymmetric
    # setup/hold budgets and pre-existing per-bit and shared adjustments.
    brute = []
    for s in (-1,0,1):
        scores = []
        for a,b in product(range(-2,3),repeat=2):
            trial = deepcopy(spec)
            trial["training_ps"] += s*3.7
            trial["data"]["a"]["deskew_ps"] += a*16.6
            trial["data"]["b"]["deskew_ps"] += b*16.6
            scores.append(sample_margin(trial))
        brute.append(max(scores))
    np.testing.assert_allclose(training["sweep"]["margin_ps"],brute)
    assert training["final_margin_ps"]==max(brute)
    spec["training_ps"] = training["training_ps"]
    for name,row in training["data"].items():
        spec["data"][name]["deskew_ps"] = row["deskew_ps"]
    replay,other_eyes = evaluate(spec)
    assert replay["data"]==result["data"] and other_eyes==eyes


def test_locked_strobe_and_whole_ui_slip():
    spec = lane()
    spec["training_ps"] = 0
    spec["data"] = {"a":dict(delay_ps=350+156.25)}
    spec["auto_train"] = dict(strobe=axis(),data=axis(0,3,10))
    result,_ = evaluate(spec)
    assert not result["training"]["feasible"] and result["training"]["final_margin_ps"]<0
    spec["auto_train"]["data"] = axis(0,5,31.25)
    result,_ = evaluate(spec)
    assert result["within_budget"]
    assert result["training"]["data"]["a"]["tap"]==5
    assert result["training"]["strobe_tap"]==0


def test_shared_only_and_tie_break():
    spec = lane()
    spec["training_ps"] = 0
    spec["data"] = {"a":dict(delay_ps=410),"b":dict(delay_ps=430)}
    spec["auto_train"] = dict(strobe=axis(0,8,10),data=axis())
    result,_ = evaluate(spec)
    assert result["within_budget"]
    assert result["training"]["strobe_tap"]==7
    spec["auto_train"] = dict(strobe=axis(0,8,10),data=axis(-3,3,10))
    trained = evaluate(spec)[0]["training"]
    # Multiple shared delays can produce the same samples. Prefer the least
    # total DQ movement and then the smallest absolute shared shift.
    assert trained["strobe_tap"]==6
    assert [row["tap"] for row in trained["data"].values()]==[0,2]


@pytest.mark.parametrize("bad",[
    None,{},dict(strobe=axis()),dict(strobe=axis(),data=axis(),ignored=True),
    *[dict(strobe=axis(),data=a) for a in (
        axis(-1.5,2),axis(0,1,0),axis(0,1,np.nan),axis(0,1,np.inf),axis(-4,-2),
        axis(0,257),axis(0,1,315),axis(False,2),axis(1,0),{"tap_ps":1})]
])
def test_invalid_training_settings(bad):
    with pytest.raises(ValueError):
        evaluate(dict(lane(),auto_train=bad))
