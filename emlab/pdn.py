"""Frequency-domain impedance of passive, linear lumped power networks."""
from __future__ import annotations

import csv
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


def sweep(spec: dict):
    """Return frequencies in Hz, complex Z[f, sense, drive] in ohms and diagnostics."""
    start = _number(spec["start_hz"], "start_hz")
    stop = _number(spec["stop_hz"], "stop_hz")
    count = spec["points"]
    if stop <= start or type(count) is not int or count < 2:
        raise ValueError("Use an increasing positive band with at least two points")
    b, p, (r, l, inv_c) = _matrices(spec)
    nodes, branches = b.shape
    size, ports = nodes+branches, p.shape[1]
    # Reserve memory for dense matrices and the frequency response.
    if max(count*ports**2, size**2, size*ports) > 4_000_000:
        raise ValueError("Dense PDN model too large. Reduce branches, ports or sweep points.")
    f = np.geomspace(start, stop, count)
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


def solve(spec: dict, out: Path | None = None) -> dict:
    """Run a multiport impedance sweep. Optionally save raw Z data and an offline report."""
    f, z, checks = sweep(spec)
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
    charts = []

    def chart(title, units, lines):
        charts.append(dict(name=title, x=f, xunit="Hz", xlog=True, yunit=units, lines=lines))

    for k, (port, name) in enumerate(zip(ports, names)):
        mag = np.abs(z[:, k, k])
        result = _extrema(f, mag)
        lines = {"Magnitude": 1000*mag}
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

    if out is not None:
        out = Path(out)
        out.mkdir(parents=True, exist_ok=True)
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
