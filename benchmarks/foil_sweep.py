"""Broadband comparison with independently measured foil parameters."""
import csv
import json
from pathlib import Path

import numpy as np

from benchmarks.itera import LINES, SOURCE, simulate
from emlab import report


def run(out, cells=24):
    out.mkdir(exist_ok=True, parents=True)
    with Path(__file__).with_name("itera_loss.csv").open() as stream:
        data = list(csv.DictReader(stream))
    grid = [float(row["GHz"]) for row in data]
    charts, rows, errors = [], [], {}
    for *section, _ in LINES:
        name = section[0]
        measured = np.array([float(row[name]) for row in data])
        lines = {"Digitized": measured}
        for law in ("hammerstad", "modified_hammerstad", "causal_hammerstad"):
            for face in ("Core-facing", "All faces"):
                label = law+" "+face
                lines[label] = simulate(*section, cells, face, grid, law)
                errors.setdefault(label, []).extend(abs(lines[label]-measured))
        lines["Smooth"] = simulate(*section, cells, "Smooth", grid)
        errors.setdefault("Smooth", []).extend(abs(lines["Smooth"]-measured))
        charts.append(dict(name=name+" four-inch loss", x=grid, xunit="GHz", yunit="dB", lines=lines))
        faces = ["trace_top", "trace_bottom", "trace_sides", "plane_lower"]
        if section[-1]:
            faces.append("plane_upper")
        delta = {face: simulate(*section, cells, face, grid, "causal_hammerstad")-lines["Smooth"]
                 for face in faces}
        charts.append(dict(name=name+" extra loss per face", x=grid, xunit="GHz", yunit="dB", lines=delta))
        for kind, series in (("loss", lines), ("single-face increment", delta)):
            for label, values in series.items():
                rows.extend([name, kind, label, g, v] for g,v in zip(grid, values))
    with (out/"sweep.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["line", "quantity", "model_or_face", "GHz", "dB"])
        writer.writerows(rows)
    result = {k+" MAE dB": float(np.mean(v)) for k,v in errors.items()}
    result.update(source=SOURCE, cells_per_height=cells, warnings=[
        "Targets are approximate digitized GMS attenuation. No raw VNA samples.",
        "Individual face increments are predictions. No separate interface measurements.",
        "All faces assumes identical roughness on every surface including edges.",
        "The quasi-TEM approximation misses high frequency microstrip dispersion."])
    report.render(out/"report.html", "I-Tera foil sensitivity", result, charts)
    (out/"summary.json").write_text(json.dumps(result, indent=2), encoding="utf8")
    return result


if __name__ == "__main__":
    print(run(Path("runs/foil_sweep")))
