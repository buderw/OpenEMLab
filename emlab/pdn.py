"""Frequency-domain impedance of passive, linear lumped power networks."""
from __future__ import annotations

import csv
import json
import math
from pathlib import Path

import numpy as np

from . import report


def _number(value, field, *, zero=False):
    if (isinstance(value, bool) or not isinstance(value, (int, float))
            or not math.isfinite(value) or value < 0 or (value == 0 and not zero)):
        raise ValueError(f"{field} must be finite and {'nonnegative' if zero else 'positive'}")
    return float(value)


def _label(value, field):
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"Expected nonempty {field}")
    return value


def _coefficients(branch):
    extras = set(branch) - {"name", "from", "to", "r_ohm", "l_h", "c_f", "parallel"}
    if extras:
        raise ValueError(f"Unsupported branch fields {sorted(extras)}")
    r, l, c = (_number(branch.get(k, 0), k, zero=True) for k in ("r_ohm", "l_h", "c_f"))
    parallel = branch.get("parallel", 1)
    if type(parallel) is not int or parallel < 1:
        raise ValueError("parallel must be a positive integer")
    if r == l == c == 0:
        raise ValueError("A branch needs at least one positive R, L or C")
    return r/parallel, l/parallel, (1/c if c else 0)/parallel


def _matrices(spec):
    ports, branches = spec["ports"], spec["branches"]
    if not ports or not branches:
        raise ValueError("Need at least one port and one branch")
    nodes = {}
    links = {}
    for branch in branches:
        a, b = (_label(branch[k], "node") for k in ("from", "to"))
        if a == b:
            raise ValueError("A branch cannot connect a node to itself")
        links.setdefault(a, set()).add(b)
        links.setdefault(b, set()).add(a)
    root = _label(ports[0]["negative"], "reference")
    if root not in links:
        raise ValueError(f"Unknown reference node {root}")
    seen, stack = {root}, [root]
    while stack:
        for other in links[stack.pop()] - seen:
            seen.add(other)
            stack.append(other)
    if len(seen) != len(links):
        raise ValueError("Disconnected network. Check each supply and return branch.")
    nodes = {name: i for i, name in enumerate(key for key in links if key != root)}

    def incidence(items, pos, neg):
        m = np.zeros((len(nodes), len(items)))
        names = set()
        for k, item in enumerate(items):
            name = _label(item["name"], "name")
            if name in names:
                raise ValueError(f"Duplicate name {name}")
            names.add(name)
            if item[pos] == item[neg]:
                raise ValueError(f"Coincident terminals on {name}")
            for key, sign in [(pos, 1), (neg, -1)]:
                node = _label(item[key], "node")
                if node not in links:
                    raise ValueError(f"Unknown node {node} at {name}")
                if node != root:
                    m[nodes[node], k] = sign
        return m

    b = incidence(branches, "from", "to")
    p = incidence(ports, "positive", "negative")
    coeff = np.array([_coefficients(branch) for branch in branches]).T
    return b, p, coeff


def _profiles(spec, f):
    """Compile frequency-only branches, leaving time-domain RLC validation strict."""
    branches, curves = [], {}
    for i, branch in enumerate(spec["branches"]):
        if "file" not in branch and "vrm" not in branch:
            branches.append(branch)
            continue
        base = {k:branch[k] for k in ("from","to","name")}
        if set(branch)==set(base)|{"file"}:
            with Path(branch["file"]).open(encoding="utf-8-sig",newline="") as stream:
                reader = csv.reader(stream)
                if next(reader,None)!=["frequency_Hz","real_ohm","imag_ohm"]:
                    raise ValueError("Expected frequency_Hz,real_ohm,imag_ohm")
                data = np.asarray(list(reader),float)
            if data.ndim!=2 or data.shape[1]!=3 or len(data)<2 or not np.isfinite(data).all():
                raise ValueError("Invalid complex impedance samples")
            hz, real, imag = data.T
            if hz[0]<=0 or np.any(np.diff(hz)<=0) or np.any(real<0) or hz[0]>f[0] or hz[-1]<f[-1]:
                raise ValueError("Need passive increasing data spanning the sweep")
            curves[i] = np.interp(np.log(f),np.log(hz),real+1j*imag)
        elif set(branch)==set(base)|{"vrm"}:
            v = branch["vrm"]
            if set(v)!={"load_line_ohm","rise_ohm","corner_hz","phase_h","phases"}:
                raise ValueError("Check VRM parameters")
            n = v["phases"]
            if type(n)!=int or n<1:
                raise ValueError("Expected positive integer phases")
            r, dr, fc, l = [_number(v[k],k) for k in ("load_line_ohm","rise_ohm","corner_hz","phase_h")]
            ratio = 1j*f/fc
            curves[i] = r+dr*ratio/(1+ratio)+2j*np.pi*f*l/n
        else:
            raise ValueError("Use either a file, a VRM or an RLC branch")
        branches.append(dict(base,r_ohm=1.))  # replaced before MNA stamping
    return dict(spec,branches=branches), curves


def sweep(spec: dict):
    """Return frequencies in Hz, complex Z[f, sense, drive] in ohms and diagnostics."""
    start = _number(spec["start_hz"], "start_hz")
    stop = _number(spec["stop_hz"], "stop_hz")
    count = spec["points"]
    if stop <= start or type(count) is not int or count < 2:
        raise ValueError("Use an increasing positive band with at least two points")
    if count>4_000_000:
        raise ValueError("Dense PDN model too large")
    f = np.geomspace(start, stop, count)
    ordinary, profiles = _profiles(spec,f)
    b, p, (r, l, inv_c) = _matrices(ordinary)
    nodes, branches = b.shape
    size, ports = nodes+branches, p.shape[1]
    # Reserve memory for dense matrices and the frequency response.
    if max(count*ports**2, size**2, size*ports) > 4_000_000:
        raise ValueError("Dense PDN model too large. Reduce branches, ports or sweep points.")
    if np.any(np.diff(f) <= 0):
        raise ValueError("Frequency samples must be distinct")
    z = np.empty((len(f), ports, ports), dtype=complex)
    rhs = np.zeros((size, ports), dtype=complex)
    rhs[:nodes] = p
    kcl = mismatch = reciprocity = 0.
    minimum = math.inf
    batch = max(1, min(256, 500_000 // max(size**2, size*ports, ports**2)))
    diag = np.arange(nodes, size)
    for i in range(0, len(f), batch):
        idx = slice(i, i+batch)
        jw = 2j * np.pi * f[idx, None]
        branch_z = r + jw*l + inv_c/jw
        for k, curve in profiles.items():
            branch_z[:,k] = curve[idx]
        # Include branch currents as unknowns so a lossless series resonance
        # does not require division by zero in an admittance stamp.
        a = np.zeros((len(jw), size, size), dtype=complex)
        a[:, :nodes, nodes:] = b
        a[:, nodes:, :nodes] = b.T
        a[:, diag, diag] = -branch_z
        try:
            solution = np.linalg.solve(a, np.broadcast_to(rhs, (len(jw), size, ports)))
        except np.linalg.LinAlgError as exc:
            raise ValueError("Singular PDN. Check for undamped resonances and ideal loops.") from exc
        volts = solution[:, :nodes, :]
        amps = solution[:, nodes:, :]
        if not np.isfinite(solution).all():
            raise ValueError("PDN produced a nonfinite response")
        z[idx] = p.T @ volts
        kcl = max(kcl, float(np.abs(b @ amps - p).max()))
        error = np.abs(b.T @ volts - branch_z[:, :, None]*amps)
        mismatch = max(mismatch, float(error.max()))
        transposed = z[idx].transpose(0, 2, 1)
        reciprocity = max(reciprocity, float(np.abs(z[idx]-transposed).max()))
        minimum = min(minimum, float(np.linalg.eigvalsh((z[idx]+transposed.conj())/2).min()))
    return f, z, {"max_current_residual_A": kcl, "max_branch_residual_V": mismatch,
                  "max_reciprocity_error_ohm": reciprocity,
                  "minimum_hermitian_eigenvalue_ohm": minimum}


def _extrema(f, magnitude):
    hi, lo = int(magnitude.argmax()), int(magnitude.argmin())
    return {"peak_ohm": float(magnitude[hi]), "peak_hz": float(f[hi]),
            "minimum_ohm": float(magnitude[lo]), "minimum_hz": float(f[lo])}


def _target(f, magnitude, target):
    if isinstance(target,dict):
        freq=np.array([_number(v,"mask frequency") for v in target["frequency_hz"]])
        values=np.array([_number(v,"mask impedance") for v in target["ohm"]])
        if (len(freq)!=len(values) or len(freq)<2 or np.any(np.diff(freq)<=0) or
                freq[0]>f[0] or freq[-1]<f[-1]):
            raise ValueError("Target mask must cover the sweep and increase in frequency.")
        limit=np.interp(np.log(f),np.log(freq),values)
    else:
        limit=np.full(len(f),_number(target,"target_ohm"))
    fail = magnitude > limit
    edges = np.diff(np.r_[False, fail, False].astype(int))
    intervals = [{"first_hz": float(f[a]), "last_hz": float(f[b-1])}
                 for a, b in zip(np.flatnonzero(edges == 1), np.flatnonzero(edges == -1))]
    return {"target_ohm": target, "sampled_pass": not intervals,
            "margin_ohm": float(np.min(limit-magnitude)), "failing_sample_ranges": intervals},limit


def _decaps(spec, baseline, *, terminal_nodes=None, evaluate=None):
    """Enumerate legal populations. Re-solve the complete coupled network for each."""
    f, initial, _ = baseline
    ports = spec["ports"]
    limits = {}
    for k, port in enumerate(ports):
        target = port.get("target_ohm", spec.get("target_ohm"))
        if target is not None:
            _, limits[k] = _target(f, np.abs(initial[:, k, k]), target)
    if not limits:
        raise ValueError("Decap search requires at least one driving impedance target.")

    def integer(value, key):
        if type(value) is not int or value < 0:
            raise ValueError(f"{key} must be a nonnegative integer")
        return value

    cfg = spec["decap_search"]
    if not isinstance(cfg, dict) or set(cfg) != {"max_count","budget_cents","parts","sites"}:
        raise ValueError("decap_search requires max_count, budget_cents, parts and sites")
    cap = integer(cfg["max_count"], "max_count")
    budget = integer(cfg["budget_cents"], "budget_cents")
    if (not isinstance(cfg["sites"], list) or not isinstance(cfg["parts"], list)
            or not 1 <= len(cfg["sites"]) <= 16 or not 1 <= len(cfg["parts"]) <= 32):
        raise ValueError("Use 1–16 sites and 1–32 capacitor parts.")
    parts = {}
    for part in cfg["parts"]:
        if (not isinstance(part,dict)
                or not {"name","cost_cents","c_f"} <= set(part) <= {"name","cost_cents","c_f","r_ohm","l_h"}):
            raise ValueError("Use name, cost_cents, c_f and optional r_ohm, l_h for each part")
        name = _label(part["name"], "part name")
        if name in parts:
            raise ValueError(f"Duplicate capacitor part {name}")
        parts[name] = (integer(part["cost_cents"], "cost_cents"),
                       _number(part["c_f"], "c_f"),
                       _number(part.get("r_ohm",0), "r_ohm", zero=True),
                       _number(part.get("l_h",0), "l_h", zero=True))
    nodes = terminal_nodes if terminal_nodes is not None else {branch[k] for branch in spec["branches"] for k in ("from", "to")}
    used = {branch["name"] for branch in spec["branches"]}
    options = []
    for site in cfg["sites"]:
        if (not isinstance(site,dict)
                or not {"name","from","to"} <= set(site) <= {"name","from","to","mount_r_ohm","mount_l_h","parts"}):
            raise ValueError("Use name, from, to and optional mount_r_ohm, mount_l_h, parts for each site")
        name = _label(site["name"], "site name")
        if name in used:
            raise ValueError(f"Duplicate site or branch name {name}")
        used.add(name)
        a, b = _label(site["from"], "node"), _label(site["to"], "node")
        if a == b or a not in nodes or b not in nodes:
            raise ValueError(f"Use distinct existing nodes at {name}")
        mr = _number(site.get("mount_r_ohm",0),"mount_r_ohm",zero=True)
        ml = _number(site.get("mount_l_h",0),"mount_l_h",zero=True)
        allowed = site.get("parts", list(parts))
        if (not isinstance(allowed,list) or not allowed or not all(isinstance(x,str) for x in allowed)
                or len(set(allowed))!=len(allowed)
                or not set(allowed)<=parts.keys()):
            raise ValueError(f"Specify unique known parts at {name}")
        choices = []
        for part in sorted(allowed):
            cents, c, r, l = parts[part]
            branch = {"name":name, "from":a, "to":b, "c_f":c, "r_ohm":r+mr, "l_h":l+ml}
            choices.append(dict(site=name, part=part, cost_cents=cents, branch=branch))
        options.append(choices)

    def populations(start, chosen, cost):
        yield chosen, cost
        if len(chosen) < cap:
            for j in range(start, len(options)):
                for choice in options[j]:
                    total = cost + choice["cost_cents"]
                    if total <= budget:
                        yield from populations(j+1, chosen+[choice], total)

    # Bound both search space and approximate dense linear algebra before running trials.
    trials, work = [], 0
    for selected, cost in populations(0, [], 0):
        size = len(nodes)-1 + len(spec["branches"]) + len(selected)
        work += len(f) * (size**3 + size**2*len(ports) + len(ports)**3)
        if len(trials) >= 4096 or work > 1_000_000_000:
            raise ValueError("Decap search too large. Reduce sites, allowed parts, count or points.")
        trials.append((selected, cost))

    def score(z):
        worst = None
        for i, limit in limits.items():
            ratio = np.abs(z[:,i,i])/limit
            peak = int(ratio.argmax())
            if worst is None or ratio[peak] > worst[0]:
                worst = float(ratio[peak]), ports[i]["name"], float(f[peak])
        return worst

    best = None
    candidates = []
    passing = 0
    for selected, cost in trials:
        branches = spec["branches"] + [choice["branch"] for choice in selected]
        response = baseline
        if selected:
            response = evaluate(branches) if evaluate else sweep(dict(spec, branches=branches))
        ratio, port, hz = score(response[1])
        passed = ratio <= 1
        passing += int(passed)
        candidates.append([cost,len(selected),ratio,passed,hz,json.dumps(port),
                           json.dumps({c["site"]:c["part"] for c in selected},sort_keys=True)])
        rank = (0, cost, len(selected), ratio) if passed else (1, ratio, cost, len(selected))
        if best is None or rank < best:
            best, winner = rank, response
            stats = dict(selected=selected, cost_cents=cost, count=len(selected),
                         worst_ratio=ratio, worst_port=port, worst_hz=hz, sampled_pass=passed)
    stats.update(evaluated=len(trials), passing=passing, baseline_ratio=score(initial)[0])
    return winner, stats, sorted(candidates)


def solve(spec: dict, out: Path | None = None) -> dict:
    """Run a multiport impedance sweep. Optionally save raw Z data and an offline report."""
    baseline = sweep(spec)
    search = None
    if "decap_search" in spec:
        (f, z, checks), search, candidates = _decaps(spec, baseline)
    else:
        f, z, checks = baseline
    ports = spec["ports"]
    names = [item["name"] for item in ports]
    warnings = []
    if checks["max_current_residual_A"] > 1e-7 or checks["max_branch_residual_V"] > 1e-7:
        warnings.append("Large nodal or branch residual. Check for undamped resonances and poor scaling.")
    if checks["minimum_hermitian_eigenvalue_ohm"] < -1e-9:
        warnings.append("The sampled impedance matrix fails the passivity check.")
    if checks["max_reciprocity_error_ohm"] > 1e-8:
        warnings.append("Matrix reciprocity error exceeds 1e-8 ohm.")
    summary = {
        "samples": len(f), "start_hz": float(f[0]), "stop_hz": float(f[-1]),
        "peak_driving_mohm": 1000*float(np.abs(z.diagonal(axis1=1, axis2=2)).max()),
        "model": "Linear series RLC branches, independent 1 A port excitations, other ports open.",
        "port_order": names, "driving": {}, "transfer": [], "checks": checks,
        "assumptions": spec, "warnings": warnings,
    }
    if search is not None:
        summary["decap_search"] = search
        if not search["sampled_pass"]:
            warnings.append("No legal capacitor population meets all sampled masks. Showing the smallest worst ratio.")
    charts = []

    def chart(title, units, lines):
        charts.append(dict(name=title, x=f, xunit="Hz", xlog=True, yunit=units, lines=lines))

    _, profiles = _profiles(spec,f)
    if profiles:
        summary["model"] += " Frequency profiles replace selected branches. VRM is a small-signal output impedance."
        summary["profile_min_ohm"] = {spec["branches"][i]["name"]:float(abs(zp).min()) for i,zp in profiles.items()}
        for name,unit,fn in [("Component impedance","ohm",abs),("Component phase","deg",lambda v:np.angle(v,deg=True))]:
            chart(name,unit,{spec["branches"][i]["name"]:fn(v) for i,v in profiles.items()})
    for k, (port, name) in enumerate(zip(ports, names)):
        mag = np.abs(z[:, k, k])
        result = _extrema(f, mag)
        lines = {"Magnitude": 1000*mag}
        if search is not None:
            lines["Before selection"] = 1000*np.abs(baseline[1][:,k,k])
        if "target_ohm" in port or "target_ohm" in spec:
            check,limit = _target(f,mag,port.get("target_ohm",spec.get("target_ohm")))
            result.update(check)
            lines["Target"] = 1000*limit
        summary["driving"][name] = result
        chart(name + " · driving impedance", "mΩ", lines)
        chart(name + " · phase", "°", {"Phase": np.angle(z[:, k, k], deg=True)})
        for m in range(k):
            transfer = np.abs(z[:, k, m])
            summary["transfer"].append({"sense": name, "drive": names[m], **_extrema(f, transfer)})
            chart(names[m] + " → " + name + " · transfer impedance", "mΩ", {"Magnitude": 1000*transfer})

    if search is not None:
        by_cost={}
        for cost,_,ratio,*_ in candidates:
            by_cost[cost]=min(by_cost.get(cost,ratio),ratio)
        if len(by_cost)>1:
            charts.append(dict(name="Best impedance relative to mask within budget", x=list(by_cost),
                xunit="cents",yunit="ratio",lines={"lowest worst ratio":np.minimum.accumulate(list(by_cost.values())),
                "mask":[1]*len(by_cost)}))
    if out is not None:
        out = Path(out)
        out.mkdir(parents=True, exist_ok=True)
        if search is not None:
            with (out/"populations.csv").open("w",newline="",encoding="utf8") as stream:
                writer=csv.writer(stream)
                writer.writerow(["cost_cents","count","worst_ratio","sampled_pass","worst_Hz","port_json","parts_by_site_json"])
                writer.writerows(candidates)
        columns = {"frequency_Hz": f}
        for k in range(len(ports)):
            for m in range(len(ports)):
                label = f"Z_{k+1}_{m+1}"
                data = z[:, k, m]
                columns[label+"_real_ohm"] = data.real
                columns[label+"_imag_ohm"] = data.imag
                columns[label+"_abs_ohm"] = np.abs(data)
                columns[label+"_phase_deg"] = np.angle(data, deg=True)
        with (out / "sweep.csv").open("w", newline="", encoding="utf-8") as fh:
            writer = csv.writer(fh)
            writer.writerow(columns)
            writer.writerows(zip(*columns.values()))
        report.render(out / "report.html", "Power delivery impedance", summary, charts)
    return summary
