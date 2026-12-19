"""DC operating point of a tree of converter packages and extracted rails."""
import csv
import json
import math
from pathlib import Path

from . import rails, report
from .rails import _items, _name, _number, _positive, _terminals


def _phases(path, stages):
    groups = {k: [] for k in stages}
    fields = "stage phase set_V plus minus weight max_A".split()
    with Path(path).open(encoding="utf-8-sig", newline="") as stream:
        rows = csv.DictReader(stream)
        if rows.fieldnames != fields:
            raise ValueError("Expected phase CSV header " + ",".join(fields))
        for row in rows:
            key = row["stage"]
            if None in row or None in row.values() or key not in stages:
                raise ValueError("Malformed phase row or unknown stage")
            if _positive(float(row["set_V"])) != stages[key]["set_V"]:
                raise ValueError("Phase setpoint conflicts with stage " + key)
            groups[key].append(dict(name=_name(row["phase"]),
                                    nodes=_terminals([row["plus"], row["minus"]]),
                                    weight=_positive(float(row["weight"])),
                                    max_A=_positive(float(row["max_A"]))))
    for key, group in groups.items():
        _items(group, "nodes weight max_A")
        if stages[key]["kind"] == "ldo" and len(group) != 1:
            raise ValueError("Use one output per linear stage")
    return groups


def _prepare(spec):
    source = _positive(spec["input_V"])
    _items(spec["packages"], "stages")
    stages = {}
    for package in spec["packages"]:
        for stage in package["stages"]:
            name = _name(stage["name"])
            if name in stages:
                raise ValueError("Stage names must be unique")
            _positive(stage["set_V"])
            _number(stage.get("idle_A", 0), 0)
            if stage["kind"] == "buck":
                if _positive(stage["efficiency"]) > 1 or "dropout_V" in stage:
                    raise ValueError("Invalid buck model")
            elif stage["kind"] == "ldo":
                _number(stage["dropout_V"], 0)
                if "efficiency" in stage:
                    raise ValueError("LDO efficiency follows from voltage and current")
            else:
                raise ValueError("Expected buck or ldo")
            stages[name] = dict(stage, package=package["name"])
    if not 1 <= len(stages) <= 32 or set(stages) != set(spec["layout"]):
        raise ValueError("Map every stage to one layout domain, up to 32")
    children = {k: [] for k in stages}
    for key, stage in stages.items():
        if "from" in stage:
            parent = _name(stage["from"])
            if parent not in stages:
                raise ValueError("Unknown parent stage")
            children[parent].append(key)
    order = [k for k in stages if "from" not in stages[k]]
    for key in order:
        order.extend(children[key])
    if len(order) != len(stages):
        raise ValueError("Cycle in power tree")
    phases = _phases(spec["file"], stages)
    domains = {}
    for key in order:
        stage, route = stages[key], spec["layout"][key]
        reg = dict(name=key, set_V=stage["set_V"], phases=phases[key],
                   sense_candidates=[_terminals(route["sense"])])
        loads = []
        for load in stage.get("loads", []):
            if set(load) - {"name", "current_A", "min_V", "max_V"}:
                raise ValueError("Unsupported load setting")
            loads.append(dict(load, target_V=stage["set_V"]))
        for child in children[key]:
            loads.append(dict(name=child, current_A=0., target_V=stage["set_V"]))
        _items(loads, "target_V current_A min_V max_V")
        if {load["name"] for load in loads} != set(route["pins"]):
            raise ValueError("Map every device and downstream stage to its input pins")
        for load in loads:
            load["nodes"] = _terminals(route["pins"][load["name"]])
        domains[key] = dict(name=key, regulators=[reg], branches=route["branches"], loads=loads)
    return source, stages, domains, children, order


def solve(spec, out=None):
    source, stages, domains, children, order = _prepare(spec)
    # Start at unloaded parent voltages and follow the high-voltage operating branch.
    vin = {k: stages[s["from"]]["set_V"] if "from" in s else source for k, s in stages.items()}
    metrics, results = {}, {}
    for iteration in range(1, 101):
        for key in reversed(order):
            stage, domain = stages[key], domains[key]
            for load in domain["loads"]:
                if load["name"] in children[key]:
                    load["current_A"] = metrics[load["name"]]["input_A"]
            result = rails.solve(dict(rails=[domain]))["rails"][key]
            results[key] = result
            regulator = result["regulators"][key]
            outputs = [p["output_V"] for p in regulator["phases"].values()]
            if min(outputs + [v["voltage_V"] for v in result["loads"].values()]) <= 0:
                raise ValueError("Nonpositive terminal voltage on " + key)
            power = result["source_W"]
            current = (power / (vin[key] * stage["efficiency"]) if stage["kind"] == "buck"
                       else regulator["total_A"]) + stage.get("idle_A", 0.)
            metrics[key] = dict(package=stage["package"], kind=stage["kind"],
                                input_A=current, input_V=vin[key], output_W=power,
                                input_W=current*vin[key], loss_W=current*vin[key]-power,
                                headroom_V=vin[key]-max(outputs)-stage.get("dropout_V", 0.))
        actual = {k: results[s["from"]]["loads"][k]["voltage_V"] if "from" in s else source
                  for k, s in stages.items()}
        if max(abs(actual[k] / vin[k] - 1) for k in stages) < 1e-11:
            break
        vin = actual
    else:
        raise ValueError("Converter input voltages did not converge")
    for key, row in metrics.items():
        if row["headroom_V"] < -1e-10:
            raise ValueError("Insufficient regulation headroom on " + key)
    input_W = sum(metrics[k]["input_W"] for k in order if "from" not in stages[k])
    useful = sum(results[k]["loads"][load["name"]]["power_W"]
                 for k in order for load in stages[k].get("loads", []))
    packages = {p["name"]: sum(m["loss_W"] for m in metrics.values() if m["package"] == p["name"])
                for p in spec["packages"]}
    copper = sum(r["total_loss_W"] for r in results.values())
    residual = input_W - useful - sum(packages.values()) - copper
    if not math.isfinite(residual) or abs(residual) > 1e-8 * max(input_W, 1):
        raise ValueError("Power balance failed")
    violations = sum(r["violations"] for r in results.values())
    summary = dict(headline=f"{input_W:.4g} W input, {violations} rail violations",
                   input_W=input_W, device_W=useful, distribution_loss_W=copper,
                   package_loss_W=packages, power_residual_W=residual, iterations=iteration,
                   efficiency=useful/input_W if input_W else None, violations=violations,
                   stages=metrics, rails=results, assumptions=spec,
                   warnings=["DC only. Fixed current sharing, constant buck efficiency and ideal regulation. "
                             "No shared return impedance across domains. Rail limits do not clip current."])
    if out is not None:
        folder = Path(out)
        folder.mkdir(exist_ok=True, parents=True)
        if any(p.exists() and p.samefile(spec["file"]) for p in
               (folder/"rails.json", folder/"report.html")):
            raise ValueError("Choose separate output folder")
        (folder/"rails.json").write_text(json.dumps(dict(rails=list(domains.values())),
                                                   indent=2, allow_nan=False)+"\n", encoding="utf8")
        report.render(folder/"report.html", "Regulator power tree", summary, [
            dict(name="Stage losses in supply order", x=list(range(1, len(order)+1)),
                 xunit="stage", yunit="W",
                 lines={"Conversion": [metrics[k]["loss_W"] for k in order],
                        "Distribution": [results[k]["total_loss_W"] for k in order]})])
    return summary
