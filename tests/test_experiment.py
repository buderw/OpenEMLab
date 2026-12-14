import csv
import json
from pathlib import Path
import numpy as np
import pytest
from emlab import experiment


def read(name):
    return json.loads(Path("examples/"+name+".json").read_text())


def test_grid(tmp_path):
    spec=read("corners")
    result=experiment.solve(spec,tmp_path)
    assert result["cases"]==9 and 0<result["passing"]<9
    with (tmp_path/"cases.csv").open() as stream:
        rows=list(csv.DictReader(stream))
    allowed=[float(r[spec["minimize"]]) for r in rows if r["pass"]=="True"]
    assert result["best"]["score"]==min(allowed)
    assert result["metrics"]["impedance_diff_ohm"]["fit"]["rmse"]<1
    assert spec==read("corners")


def test_seeded_draws_and_units():
    a=experiment.cases(read("yield"))
    assert len(a)==24 and a==experiment.cases(read("yield"))
    assert experiment.quantity("1000 um","width_mm")==1
    assert experiment.quantity("3.2 GHz","reference_hz")==3.2e9
    with pytest.raises(ValueError):
        experiment.quantity("1 V","length_mm")
    for bad in ({"grid":{"x":[1]}},{"grid":{"x":[1]*257}},{"grid":{}},{"table":{},"grid":{}}):
        with pytest.raises(ValueError):
            experiment.cases(bad)


def test_csv_and_callback(tmp_path):
    spec=read("dc_batch")
    assert experiment.cases(spec)[-1]["plating_mm"]==.025
    r=experiment.solve(spec,tmp_path,objective=lambda v:-v["loss_W"])
    assert r["passing"]==3 and r["best"]["case"]==3
    assert r["metrics"]["load_V"]["min_case"]==5


def test_rail_batch(tmp_path):
    spec=dict(study="rails",base=read("rails"),grid={"rails.1.loads.0.current_A":[.5,1.]},
              metrics={"total_loss_W":{},"min_load_V":{"min":1}})
    r=experiment.solve(spec,tmp_path)
    assert r["passing"]==2 and r["metrics"]["total_loss_W"]["max_case"]==2


def test_fit():
    x=np.arange(10)[:,None]
    y=x[:,0]**2-3*x[:,0]+2
    assert experiment.fit(x,y)["rmse"]<1e-10
    assert experiment.fit(np.zeros_like(x),y) is None
