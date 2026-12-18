"""Smooth and measured-Rq Hammerstad runs against approximate 4-inch GMS loss from Figs. 10-11."""
import csv
from pathlib import Path

import numpy as np

from emlab import pair, report

SOURCE = "https://www.simberian.com/AppNotes/14-WA2_Shlepnev_Nwachukwu_DesignCon2012_final.pdf"
GHz = [10, 20, 30]
# Figs. 3-4 in mils, then approximate red-star attenuation in positive dB.
# Name, top and bottom widths, copper thickness, lower and upper heights, loss.
LINES = [
    ("1080 RTF top", 8.7, 8.975, 2.05, 3.9, None, [1.8, 3.1, 4.4]),
    ("1080 RTF L3", 4.3, 3.975, .775, 3.15, 3.9, [3.4, 5.5, 7.5]),
    ("2116 VLP L6", 5.05, 5.725, .775, 4.9, 5.05, [2.5, 4.2, 6.1]),
    ("2116 VLP bottom", 12.92, 12.22, 1.625, 5.3, None, [1.7, 3.0, 4.3]),
]


def simulate(name, w1, w2, t, lower, upper, cells, model, grid=GHz, law='hammerstad'):
    er, df = (3.0, .003) if name.startswith("1080") else (3.3, .0034)

    def ply(h):
        return dict(thickness_mm=h*.0254, er=er, tan_delta=df,
                    dielectric_model="wideband", reference_hz=2e9)

    spec = dict(width_mm=(w1+w2)*.0127, thickness_mm=t*.0254,
                below_layers=[ply(lower)], cells_per_height=cells,
                gap_mm=3, padding_heights=10, length_mm=101.6,
                frequency_hz=[g*1e9 for g in grid], rho_ohm_m=1.724e-8)
    if upper:
        spec.update(kind="stripline", above_layers=[ply(upper)])
    rough = dict(model=law, rms_um=2.6 if "RTF" in name else .68)
    if law != "hammerstad":
        rough["roughness_factor"] = 1.85 if "RTF" in name else 1.3
    if model == "Core-facing":
        faces = ["trace_bottom"]
        if upper:
            faces = (["trace_top", "plane_upper"] if "RTF" in name
                     else ["trace_bottom", "plane_lower"])
        spec["face_roughness"] = dict.fromkeys(faces, rough)
    elif model == "All faces":
        spec.update(trace_roughness=rough, plane_roughness=rough)
    elif model != "Smooth":
        spec["face_roughness"] = {model: rough}
    modes = pair.solve(spec)["modes"]
    return np.mean([m["alpha_np_per_m"] for m in modes.values()], axis=0)*.1016*20/np.log(10)


def run(out):
    out.mkdir(parents=True, exist_ok=True)
    rows, charts = [], []
    for *section, measured in LINES:
        lines = {"Approx. measured": measured}
        for model in ("Smooth", "Core-facing", "All faces"):
            for cells in (12, 24, 36):
                loss = simulate(*section, cells, model)
                if cells == 36:
                    lines[model] = loss
                for ghz, target, predicted in zip(GHz, measured, loss):
                    rows.append(dict(line=section[0], GHz=ghz, cells=cells, approx_measured_dB=target,
                                     model=model, simulated_dB=predicted, error_dB=predicted-target))
        charts.append(dict(name=section[0], x=GHz, xunit="GHz", yunit="dB", lines=lines))
    with (out/"results.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    report.render(out/"report.html", "I-Tera four-inch modal attenuation",
                  dict(source=SOURCE, warnings=[
                      "Approximate plot readings from Figures 10 and 11. Positive values mean loss.",
                      "Hammerstad uses measured RMS heights. Core-facing means the trace underside on microstrip and both core interfaces on stripline. All faces is a sensitivity check.",
                      "Quasi-TEM microstrip omits high-frequency full-wave dispersion."]), charts)


if __name__ == "__main__":
    run(Path("runs/itera"))
