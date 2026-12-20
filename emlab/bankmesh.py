"""Bidirectional mesh sensitivity of a coupled differential channel."""
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from . import osfp, portstudy
from .board import _positive

METRICS = ("reflection", "transmission", "conversion", "NEXT", "FEXT", "delay_ps")


def validate(cfg, sections):
    keys = {"margin_mm", "target_mm", "max_passes", "required_changes", "limits"}
    if not isinstance(cfg, dict) or set(cfg) != keys:
        raise ValueError("via_convergence requires " + ", ".join(sorted(keys)))
    limits = cfg["limits"]
    if not isinstance(limits, dict) or set(limits) != set(METRICS):
        raise ValueError("Bank via limits require " + ", ".join(METRICS))
    for key in METRICS:
        _positive(limits[key], key)
    for key in ("margin_mm", "target_mm"):
        _positive(cfg[key], key)
    steps, passes = cfg["required_changes"], cfg["max_passes"]
    if type(steps) != int or type(passes) != int or not 2 <= steps <= passes <= 5:
        raise ValueError("Use 2 <= required_changes <= max_passes <= 5.")
    windows = [w for w in sections if w["type"] == "cutout"]
    if not windows:
        raise ValueError("Bank via convergence requires a cutout or hybrid window.")
    for w in windows:
        if (w.get("volume_mesher", "extruded") != "extruded" or
                set(w) & {"via_refine", "adaptive_sweep", "remove_delay_ps"}):
            raise ValueError("Use direct extruded windows without fixed via refinement or delay removal.")


def peaks(f, a, b, labels):
    """Compare mixed modes for all differential drives, including reverse crosstalk."""
    if len(f)<3 or not np.isfinite(f).all() or np.any(np.diff(f)<=0):
        raise ValueError("Use at least three increasing frequencies for via convergence.")
    n=len(labels)
    if a.shape != b.shape or a.shape != (len(f), 4*n, 4*n) or not np.isfinite([a, b]).all():
        raise ValueError("Expected two finite 4*N-port sweeps on the same grid.")
    delta = abs(a[:, :, :2*n] - b[:, :, :2*n])
    dst, src = np.indices((2*n, 2*n))
    same_lane = dst % n == src % n
    same_end = dst // n == src // n
    results = {}

    def record(key, values, targets, drives):
        k, j = np.unravel_index(values.argmax(), values.shape)
        d, s = int(targets[j]), int(drives[j])
        row = dict(value=float(values[k, j]), driven=labels[s % n], observed=labels[d % n],
                   drive_end="near" if s < n else "far", output_end="near" if d % (2*n) < n else "far",
                   frequency_Hz=float(f[k]))
        if key == "delay_ps":
            row["interval_end_Hz"] = float(f[k + 1])
        results[key] = row

    for key, mask in (("reflection", same_lane & same_end), ("transmission", same_lane & ~same_end),
                      ("NEXT", ~same_lane & same_end), ("FEXT", ~same_lane & ~same_end)):
        d, s = np.nonzero(mask)
        if len(s):
            record(key, delta[:, d, s], d, s)
    record("conversion", delta[:, 2*n:, :].reshape(len(f), -1), dst.ravel()+2*n, src.ravel())
    d, s = np.nonzero(same_lane & ~same_end)
    delay = np.column_stack([abs(portstudy._delay(f, a[:, i, j]) - portstudy._delay(f, b[:, i, j]))
                             for i, j in zip(d, s)])
    record("delay_ps", delay, d, s)
    return results


def failures(changes, limits):
    return [f"{key} {r['value']:.5g} > {limits[key]:g} ({r['drive_end']} {r['driven']} to "
            f"{r['output_end']} {r['observed']})" for key, r in changes.items() if r["value"] > limits[key]]


def window(item, f, z, out, cfg, labels):
    if f is None or len(f) < 3:
        raise ValueError("Bank via convergence needs at least three direct frequencies.")
    rows = []
    previous = None
    streak = 0
    with TemporaryDirectory(dir=out) as tmp:
        for n in range(cfg["max_passes"]+1):
            local = dict(margin_mm=cfg["margin_mm"], target_mm=cfg["target_mm"], passes=n)
            section = dict(item, via_refine=local) if n else item
            opts={} if len(labels)==8 else {"lanes":len(labels)}
            _, s, details = osfp._section(section, f, z, Path(tmp) if out else None, **opts)
            info = details["details"]
            if not info["via_geometry"]:
                if out:
                    (Path(tmp)/"field.vtu").replace(Path(out)/"field.vtu")
                return s, details, None
            row = dict(passes=n, free_edges=info["mesh"]["free_edges"], tetrahedra=info["mesh"]["tetrahedra"],
                       max_singular_value=details["max_singular_value"], reciprocity_error=details["reciprocity_error"])
            row["sample_checks_passed"] = row["max_singular_value"] <= 1.00001 and row["reciprocity_error"] <= 1e-6
            if n:
                if row["free_edges"] <= rows[-1]["free_edges"]:
                    raise ValueError("Bank via mesh stopped growing before convergence. Reduce target_mm.")
                row["peaks"] = peaks(f, osfp.modes(s), osfp.modes(previous), labels)
                reasons = failures(row["peaks"], cfg["limits"])
                if not row["sample_checks_passed"] or not rows[-1]["sample_checks_passed"]:
                    reasons.append("passivity or reciprocity")
                row["failures"] = reasons
                streak = 0 if reasons else streak+1
            rows.append(row)
            if streak >= cfg["required_changes"]:
                info["via_convergence"] = dict(history=rows, selected=local, limits=cfg["limits"],
                                               required_changes=cfg["required_changes"])
                if out:
                    (Path(tmp)/"field.vtu").replace(Path(out)/"field.vtu")
                return s, details, previous
            previous = s
    errors = [f"pass {r['passes']} {reason}" for r in rows[-cfg["required_changes"]:] for reason in r["failures"]]
    raise ValueError(f"Bank via refinement failed in {details['name']}. " + ", ".join(errors))
