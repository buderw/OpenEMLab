"""Use measured launch bases with field-solved propagation for a held-out length."""
import csv
import json
from pathlib import Path

import numpy as np
from skrf.network import s2t, t2s

from emlab import linefit, network, report, twoline
from .backplane import CHECKS, fetch


def propagate(short, long, tracked, solved, extra_m):
    """Keep the endpoint eigenvectors, replacing the propagation eigenvalues."""
    if not np.isfinite(extra_m) or extra_m <= 0 or np.shape(solved) != (len(short),):
        raise ValueError("Supply a positive added length and one propagation sample per frequency.")
    if not np.isfinite(solved).all() or np.any(solved.real < 0):
        raise ValueError("Require finite passive propagation.")
    base = s2t(short)
    roots, vectors = np.linalg.eig(np.linalg.solve(base, s2t(long)))
    condition = np.linalg.cond(vectors)
    if condition.max() > 1e7 or np.min(abs(roots[:, 0] - roots[:, 1])) < 1e-8:
        raise ValueError("Ambiguous endpoint eigenbasis.")
    forward = np.argmin(abs(roots - np.exp(-tracked[:, None])), axis=1)
    sign = np.where(np.arange(2) == forward[:, None], -1., 1.)
    scale = np.exp(sign * solved[:, None] * extra_m)
    result = t2s(base @ (vectors * scale[:, None, :]) @ np.linalg.inv(vectors))
    if not np.isfinite(result).all():
        raise ValueError("Invalid predicted scattering.")
    return result, condition


def predict(spec, f, short, long, z):
    lo, hi = spec["endpoint_fit"]["band_hz"]
    extended = spec["band_hz"][1]
    if not lo < hi < extended < f[-1]:
        raise ValueError("Require distinct calibration and extrapolation bands.")
    length = (spec["long"]["length_mm"] - spec["short"]["length_mm"]) * .001
    extra = (spec["holdout"]["length_mm"] - spec["short"]["length_mm"]) * .001
    if not 0 < extra < length:
        raise ValueError("Holdout length must lie inside the endpoints.")
    g, separation, det = twoline.extract(f, short, long, length, spec["effective_er_estimate"])
    nominal, impedance = linefit.simulate(spec["pair"], f, extra * 1000)
    fitted, audit = linefit.calibrate(spec["pair"], f, g, long, z, spec["endpoint_fit"])
    wide = dict(spec["endpoint_fit"], band_hz=[lo, extended])
    gamma, wide_audit = linefit.calibrate(spec["pair"], f, g, long, z, wide)
    predictions = {}
    for key, model in (("Nominal", nominal), ("Endpoint fit", fitted), ("Extended fit", gamma)):
        predictions[key], cond = propagate(short, long, g * length, model, extra)
    predictions["Interpolation"] = twoline.interpolate(short, long, g * length, extra / length)
    return predictions, dict(nominal_impedance_ohm=impedance, calibration=audit, extended_calibration=wide_audit, extra_m=extra,
                             min_root_separation=float(separation.min()), peak_condition=float(cond.max()),
                             peak_determinant_error=float(det.max()))


def errors(f, measured, predicted):
    a, b = measured[:, 1, 0], predicted[:, 1, 0]
    if min(abs(a).min(), abs(b).min()) < 1e-6:
        raise ValueError("Transmission null prevents phase comparison.")
    residual = np.unwrap(np.angle(b * a.conj()))
    slope = np.polyfit(f, residual, 1)[0]
    loss_error = network.db(a) - network.db(b)
    result = dict(within_half_dB_percent=float(100*np.mean(abs(loss_error)<=.5)),
                  insertion_bias_dB=float(loss_error.mean()), insertion_peak_dB=float(abs(loss_error).max()),
                  insertion_peak_hz=float(f[np.argmax(abs(loss_error))]),
                  measured_minus_predicted_delay_ps=float(slope * 1e12 / (2 * np.pi)),
                  insertion_MAE_dB=float(abs(loss_error).mean()),
                  phase_MAE_deg=float(abs(np.angle(a * b.conj(), deg=True)).mean()),
                  peak_singular_value=float(np.linalg.svd(predicted, compute_uv=False).max()))
    for key, i, j in (("SDD21", 1, 0), ("SDD11", 0, 0), ("SDD22", 1, 1)):
        result[key + "_complex_RMS"] = float(np.sqrt(np.mean(abs(measured[:, i, j] - predicted[:, i, j])**2)))
    return result


def run(out):
    out.mkdir(parents=True, exist_ok=True)
    fetch(Path("runs/te_measured"))
    spec = json.loads(Path("examples/twoline.json").read_text())

    def read(key):
        row = spec[key]
        f, s, z = network.read(row["file"], row["order"])
        keep = (f >= spec["band_hz"][0]) & (f <= 25e9)
        m = network.T @ s[keep] @ network.T.T
        return f[keep], m[:, :2, :2], z, float(network.db(abs(m[:, 2:, :2]).max()))

    f, a, z, ca = read("short")
    grid, b, zb, cb = read("long")
    if not np.array_equal(grid, f) or z != zb:
        raise ValueError("Endpoint grids and references must match.")
    predictions, result = predict(spec, f, a, b, z)
    grid, h, zh, ch = read("holdout")
    if not np.array_equal(grid, f) or z != zh or f[-1] != 25e9:
        raise ValueError("Require matching holdout through 25 GHz.")
    result.update(inputs_sha256=CHECKS, samples=len(f), peak_conversion_dB=max(ca, cb, ch),
                  warnings=["Endpoint eigenvectors and the short path use measurements across the entire band.",
                            "Interpolation uses measured propagation. All fits use the pair solver.",
                            "Extended fit trains through 20 GHz. Only extension scores exclude both fit bands.",
                            "Assumes repeated launches and negligible common-mode coupling. No delay correction.",
                            "The same middle channel has been studied previously. This is retrospective validation."])
    result["relative_to_interpolation"] = {}
    for key, use in (("full", f > 0), ("above_fit", f > spec["endpoint_fit"]["band_hz"][1]),
                     ("extension", f > spec["band_hz"][1])):
        result[key] = {k: errors(f[use], h[use], s[use]) for k, s in predictions.items()}
        # A common launch basis isolates the effect of changing the propagation model.
        reference = predictions["Interpolation"][use]
        result["relative_to_interpolation"][key] = {
            k: errors(f[use], reference, predictions[k][use]) for k in ("Nominal", "Endpoint fit", "Extended fit")
        }
    phase = {k: np.rad2deg(np.unwrap(np.angle(v[:, 1, 0] * h[:, 1, 0].conj()))) for k, v in predictions.items()}
    charts = [dict(name="Unwrapped SDD21 phase error", x=f / 1e9, xunit="GHz", yunit="deg", lines=phase)]
    relative = {k: predictions[k][:, 1, 0] / predictions["Interpolation"][:, 1, 0]
                for k in ("Endpoint fit", "Extended fit")}
    charts.append(dict(name="SDD21 magnitude relative to measured interpolation", x=f / 1e9,
                       xunit="GHz", yunit="dB", lines={k: network.db(v) for k,v in relative.items()}))
    charts.append(dict(name="SDD21 phase relative to measured interpolation", x=f / 1e9,
                       xunit="GHz", yunit="deg", lines={k: np.rad2deg(np.unwrap(np.angle(v))) for k,v in relative.items()}))
    charts.append(dict(name="Insertion loss error (positive means excess predicted loss)", x=f / 1e9,
                       xunit="GHz", yunit="dB", lines={k: network.db(h[:,1,0])-network.db(v[:,1,0])
                                                     for k,v in predictions.items()}))
    columns = {"frequency_hz": f}
    for term, i, j in (("SDD21", 1, 0), ("SDD11", 0, 0), ("SDD22", 1, 1)):
        values = {k: s[:, i, j] for k, s in {"Measured": h, **predictions}.items()}
        for k, v in values.items():
            columns[k + "_" + term + "_real"] = v.real
            columns[k + "_" + term + "_imag"] = v.imag
        for suffix, unit, lines in (
                ("", "dB", {k: network.db(v) for k, v in values.items()}),
                (" complex error", "linear", {k: abs(values[k] - values["Measured"]) for k in predictions})):
            charts.append(dict(name=term + suffix, x=f / 1e9, xunit="GHz", yunit=unit, lines=lines))
    with (out / "comparison.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(columns)
        writer.writerows(zip(*columns.values()))
    checks = []
    result["warnings"].append("The 0.5 dB screen is a project target at sampled frequencies only. It is not a compliance limit.")
    with (out / "band_scores.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["band", "method", *result["extension"]["Nominal"]])
        for band in ("full", "above_fit", "extension"):
            for method, scores in result[band].items():
                writer.writerow([band, method, *scores.values()])
                if band=="extension":
                    peak=scores["insertion_peak_dB"]
                    checks.append(dict(comparison=method+" (20 < f <= 25 GHz)",
                                       metric="Insertion loss (dB)", value=peak,limit=.5,passed=peak<=.5))
    result["checks"]=checks
    result["extended_fit_MAE_dB_above_20_GHz"]=result["extension"]["Extended fit"]["insertion_MAE_dB"]
    result["extended_fit_percent_within_0.5_dB_above_20_GHz"]=result["extension"]["Extended fit"]["within_half_dB_percent"]
    (out / "summary.json").write_text(json.dumps(result, indent=2, allow_nan=False))
    report.render(out / "report.html", "Differential backplane length holdout", result, charts, acceptance=checks)
    return result


if __name__ == "__main__":
    print(json.dumps(run(Path("runs/field_holdout"))["above_fit"], indent=2))
