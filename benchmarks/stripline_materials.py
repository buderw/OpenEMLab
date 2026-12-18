"""Offline 10 GHz phase checks using Simonovich Tables 1-2 and Figs. 15, 17."""
import csv
import json
from pathlib import Path

import numpy as np
from scipy.constants import c

from emlab import pair, report

SOURCE = ("https://wildrivertech.com/wp-content/uploads/2020/05/Practical-Method-Model-"
          "Effective-Permittivity-and-Phase-Delay-Due-to-Conductor-Surface-Roughness-"
          "white-paper-20170128.pdf")
F = 10e9
MESH = [12, 24, 36]
# Core and prepreg entries give thickness in mm, Dk and Df at 10 GHz.
CASES = {
    "FR408HR": dict(core=(.30460, 3.65, .0094), prepreg=(.26900, 3.59, .0095),
                    width_mm=.27920, thickness_mm=.03173, length_mm=152.4,
                    rz_um=(3.048, 4.445), measured=3.761),
    "N4000-13EP": dict(core=(.249, 3.83, .0085), prepreg=(.231, 3.72, .0085),
                       width_mm=.251, thickness_mm=.01523, length_mm=101.6,
                       measured=3.867),
}


def layer(params, rz_um):
    h, er, df = params
    return dict(thickness_mm=h, er=er*h/(h-2e-3*rz_um), tan_delta=df)


def simulate(case, cells, corrected=False):
    lower, upper = case["rz_um"] if corrected else (0, 0)
    core = layer(case["core"], lower)
    prepreg = layer(case["prepreg"], upper)
    spec = dict(kind="stripline", below_layers=[core], above_layers=[prepreg],
                gap_material=dict(er=prepreg["er"], tan_delta=prepreg["tan_delta"]),
                gap_mm=5, padding_heights=8, cells_per_height=cells,
                width_mm=case["width_mm"], thickness_mm=case["thickness_mm"],
                length_mm=case["length_mm"], frequency_hz=[F], rho_ohm_m=1.724e-8)
    modes = pair.solve(spec)["modes"]
    indices = np.array([m["beta_rad_per_m"][0] for m in modes.values()])*c/(2*np.pi*F)
    dk = float(indices.mean()**2)
    return dict(cells=cells, measured=case["measured"], simulated=dk,
                error_pct=100*(dk/case["measured"]-1),
                modal_dk_split=float(np.ptp(indices**2)))


def run(out):
    out.mkdir(exist_ok=True, parents=True)
    rows, charts = [], []
    summary = dict(source=SOURCE, inputs=CASES, frequency_hz=F, warnings=[
        "Nominal rectangular traces with smooth copper. The reference traces have tapered edges.",
        "Equation 15 changes dielectric permittivity only. These checks cover phase only.",
        "Nelco foil is VLP in the text and RTF in Table 2. Drum Ra cannot supply Rz."])
    for name, case in CASES.items():
        lines = {"Measured": [case["measured"]]*len(MESH)}
        for model in (["Nominal", "Equation 15"] if "rz_um" in case else ["Nominal"]):
            series = [dict(material=name, model=model,
                           **simulate(case, n, model != "Nominal")) for n in MESH]
            rows.extend(series)
            lines[model] = [r["simulated"] for r in series]
            summary[f"{name} {model} error %"] = series[-1]["error_pct"]
        charts.append(dict(name=name+" effective permittivity at 10 GHz", x=MESH,
                           xunit="cells per height", yunit="Dk", lines=lines))
    with (out/"results.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    summary["results"] = rows
    (out/"summary.json").write_text(json.dumps(summary, indent=2), encoding="utf8")
    report.render(out/"report.html", "Stripline phase at 10 GHz", summary, charts)


if __name__ == "__main__":
    run(Path("runs/stripline_materials"))
