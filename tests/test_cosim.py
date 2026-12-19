import csv
import json
from pathlib import Path

import pytest

from emlab import board, cosim


def setup_case():
    spec = json.loads(Path("examples/cosim.json").read_text())
    del spec["layout"]
    return spec


def test_loaded_full_duty_thermal_response():
    # Equilibrium at 2 A, 1 V output and 0.25 ohm switch. Fixed 1 W heating.
    import math
    spec = dict(setup_case(), target_V=1.5, input_V=1.5, initial_V=1, initial_A=2,
                load_steps=[[0, .5]], on_ohm=.25, tempco_per_K=0, cycles=100)
    r = cosim.solve(spec)
    t = spec["cycles"]/spec["switch_Hz"]
    rise = spec["thermal_K_W"]*(1-math.exp(-t/(spec["thermal_K_W"]*spec["thermal_J_K"])))
    assert r["final_C"] == pytest.approx(25+rise)
    assert r["final_A"] == pytest.approx(2)
    assert r["switch_J"] == pytest.approx(t)
    assert r["load_J"] == pytest.approx(2*t)
    heated = cosim.solve(dict(spec, tempco_per_K=.01))
    assert heated["final_A"] < r["final_A"]


def test_layout_remote_sense_and_balance(tmp_path):
    spec = json.loads(Path("examples/cosim.json").read_text())
    r = cosim.solve(spec, tmp_path)
    dc = board.solve(json.loads(Path("examples/board_vias.json").read_text()))
    assert r["loop_ohm"] == pytest.approx(dc["loop_ohm"])
    assert abs(r["energy_error_J"]) < 1e-10*r["input_J"]
    with (tmp_path/"transient.csv").open() as stream:
        samples = list(csv.DictReader(stream))
    assert len(samples) == 1 + spec["ticks"]*spec["cycles"]
    assert float(samples[0]["remote_V"]) == pytest.approx(1.5/(1+r["loop_ohm"]))
    for index in (0, 8000, 24000):
        data = samples[index:index+100]
        assert sum(float(x["switch_V"])>0 for x in data) == round(float(data[0]["duty"])*100)
        assert len({x["adc_V"] for x in data}) == 1
        assert abs(float(data[0]["remote_V"])-float(data[0]["adc_V"])) <= .001001
    assert (tmp_path/"report.html").is_file()


def test_step_refinement_with_fixed_pwm():
    spec = dict(setup_case(), cycles=4, ticks=4, load_steps=[[0,1]], kp_per_V=0, ki_per_V_s=0, tempco_per_K=0)
    v = [cosim.solve(dict(spec,substeps=n))["final_V"] for n in (1,2,4,16)]
    assert abs(v[2]-v[-1]) < .3*abs(v[1]-v[-1]) < .09*abs(v[0]-v[-1])


@pytest.mark.parametrize("changes", [dict(load_steps=[[1,1]]),dict(load_steps=[[0,1],[0,2]]),
                       dict(adc_step_V=0), dict(substeps=-1),dict(ticks=True),dict(on_ohm=-1),
                       dict(loop_ohm=.1,layout={})])
def test_invalid(changes):
    with pytest.raises(ValueError):
        cosim.solve({**setup_case(),**changes})
