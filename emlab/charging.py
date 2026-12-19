"""Coupled charge reservoirs with sampled discharge switches."""
import csv
import json
import math
from pathlib import Path
import re

import numpy as np
from . import report


def _number(x, positive=False):
    if type(x) not in (int, float) or not math.isfinite(x) or (positive and x <= 0):
        raise ValueError("Expected a finite value with appropriate sign")
    return float(x)


def _names(items):
    names = [item["name"] for item in items]
    if (not all(isinstance(n, str) and re.fullmatch("[A-Za-z][A-Za-z0-9_]*", n) for n in names)
            or len(set(names)) != len(names)):
        raise ValueError("Use unique alphanumeric names starting with a letter")
    return names


def _temperature(value):
    if isinstance(value, dict):
        path = Path(value["file"])
        if path.suffix.lower() != ".json":
            raise ValueError("Expected thermal JSON")
        value = json.loads(path.read_text(encoding="utf-8-sig"))["thermal"]["steady_peak_C"]
    if _number(value) <= -273.15:
        raise ValueError("Invalid temperature")
    return float(value)


def solve(spec, out=None):
    nodes, paths = spec["nodes"], spec["paths"]
    n, m = len(nodes), len(paths)
    if not 1 <= n <= 24 or not 1 <= m <= 64:
        raise ValueError("Use 1 to 24 nodes and 1 to 64 paths")
    names, labels = _names(nodes), _names(paths)
    temp = _temperature(spec["temperature_C"])
    if any(node["region"] not in ("surface", "internal") for node in nodes):
        raise ValueError("Use surface or internal reservoirs")
    v = np.array([_number(node.get("initial_V", 0)) for node in nodes])
    incidence = np.zeros((m, n))
    cap, leakage, on, trigger, hold = np.zeros((5, m))
    air = np.zeros(m, bool)
    for j, p in enumerate(paths):
        a, b = p["between"]
        if a == b:
            raise ValueError("Path endpoints must differ")
        for key, sign in ((a, 1), (b, -1)):
            if key != "0":
                incidence[j, names.index(key)] = sign
        cap[j] = _number(p["capacitance_F"], True)
        leakage[j] = 1/_number(p["leakage_ohm"], True)
        on[j] = 1/_number(p["arc_ohm"], True)
        if on[j] <= leakage[j] or p["medium"] not in ("air", "solid"):
            raise ValueError("Use air or solid with arc resistance lower than leakage resistance")
        air[j] = p["medium"] == "air"
        if air[j]:
            hold[j] = _number(p["hold_fraction"], True)
            if hold[j] >= 1:
                raise ValueError("Air hold fraction must be below one")
        elif "hold_fraction" in p:
            raise ValueError("Solid breakdown latches for the rest of the study")
        scale = 1 + _number(p["strength_per_K"])*(temp-25)
        trigger[j] = _number(p["gap_mm"], True)*_number(p["strength_V_mm"], True)*scale
    if np.any(trigger <= 0) or not np.isfinite(trigger).all():
        raise ValueError("Require positive temperature-adjusted breakdown voltages")
    c = incidence.T @ (cap[:, None]*incidence)
    if np.linalg.cond(c) > 1e12:
        raise ValueError("Check for floating or ill-conditioned capacitive reservoirs")

    dt = _number(spec["step_s"], True)
    steps = spec["steps"]
    if type(steps) != int or not 1 <= steps <= 50000 or steps*(m+n) > 1500000:
        raise ValueError("Check step count or reduce network size")
    changes = {}
    last = -1
    for row in spec["injection"]:
        index, values = row["step"], row["current_A"]
        if (type(index) != int or not last < index < steps or not isinstance(values, dict)
                or not set(values) <= set(names)):
            raise ValueError("Use increasing injection steps and known nodes")
        changes[index] = np.array([_number(values.get(key, 0)) for key in names])
        last = index
    if 0 not in changes:
        raise ValueError("Specify injection at step zero")

    time = np.arange(steps+1)*dt
    history = np.zeros((steps+1, n))
    switches = np.zeros((steps+1, m), bool)
    active = np.zeros(m, bool)
    history[0] = v
    injected, drained = np.zeros((2, n))
    arc, bleed = np.zeros((2, m))
    source = damping = 0.
    for i in range(steps+1):
        stress = abs(incidence @ v)
        active = (stress >= trigger) | (active & (~air | (stress > hold*trigger)))
        switches[i] = active
        if i == steps:
            break
        if i in changes:
            current = changes[i]
        conductance = leakage + active*on
        g = incidence.T @ (conductance[:, None]*incidence)
        # Implicit RC step. Switches use the previous endpoint's field.
        new = np.linalg.solve(c + dt*g, c@v + dt*current)
        drop = incidence @ new
        injected += dt*current
        drained += dt*(g@new)
        source += dt*(current@new)
        arc += dt*on*active*drop**2
        bleed += dt*leakage*drop**2
        damping += .5*(new-v)@c@(new-v)
        history[i+1] = v = new
    stored = .5*(v@c@v-history[0]@c@history[0])
    charge = history@c
    peak = abs(history@incidence.T).max(axis=0)
    margins = trigger-peak
    details = {}
    for j, key in enumerate(labels):
        starts = np.flatnonzero(switches[:, j] & ~np.r_[False, switches[:-1, j]])
        details[key] = dict(trigger_V=float(trigger[j]), peak_V=float(peak[j]), margin_V=float(margins[j]),
                            starts=len(starts), first_s=float(time[starts[0]]) if len(starts) else None,
                            arc_J=float(arc[j]), leakage_J=float(bleed[j]))
    warnings = ["Sampled thresholds with supplied uniform-field strengths. No arc chemistry, field crowding, "
                "thermal feedback or insulation lifetime prediction. Screening only.",
                "Refine time steps to check discharge timing and dissipation. Backward Euler adds numerical damping."]
    if damping > .01*(sum(arc)+sum(bleed)):
        warnings.append("Numerical damping exceeds 1% of dissipated energy. Reduce step_s.")
    result = dict(headline=f"{int((margins<=0).sum())} paths reached threshold",
                  temperature_C=temp, min_margin_V=float(margins.min()), paths=details,
                  final_V=dict(zip(names, v.tolist())), final_C=dict(zip(names, charge[-1].tolist())),
                  injected_C=dict(zip(names, injected.tolist())), net_outflow_C=dict(zip(names, drained.tolist())),
                  charge_error_C=float(abs(charge[-1]-charge[0]-injected+drained).max()),
                  source_J=float(source), stored_change_J=float(stored), numerical_loss_J=float(damping),
                  energy_error_J=float(source-stored-sum(bleed)-sum(arc)-damping),
                  assumptions=spec, warnings=warnings)
    if out:
        out = Path(out)
        out.mkdir(parents=True, exist_ok=True)
        with (out/"transient.csv").open("w", newline="", encoding="utf8") as stream:
            writer = csv.writer(stream)
            writer.writerow(["time_s"]+[k+"_V" for k in names]+[k+"_C" for k in names]+[k+"_on" for k in labels])
            writer.writerows(zip(time, *history.T, *charge.T, *switches.astype(int).T))
        charts = [dict(name=title, x=time, xunit="s", yunit=unit, lines=dict(zip(keys, values.T)))
                  for title, unit, keys, values in [
                      ("Node voltage", "V", names, history), ("Free charge", "C", names, charge),
                      ("Absolute stress relative to threshold", "ratio", labels, abs(history@incidence.T)/trigger)]]
        report.render(out/"report.html", "Dielectric charging and discharge", result, charts)
    return result
