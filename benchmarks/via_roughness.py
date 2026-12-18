"""Synthetic differential wave-port via mesh check with a smooth reference."""
import csv
import json
from pathlib import Path

import numpy as np

from emlab import cutout, network, report


def run(out):
    out.mkdir(parents=True, exist_ok=True)
    spec = json.loads(Path("examples/causal_via.json").read_text())
    rows, curves = [], {}
    summary = dict(warnings=["Synthetic launch with perturbative metal loss. No measured reference.",
                             "Mesh differences include port changes. Check convergence before interpreting small loss shifts."])
    pitches = (.51, .41, .34, .31, .28)
    for pitch in pitches:
        result = cutout.solve(dict(spec, mesh_mm=pitch))
        f = np.array(result["frequency_hz"])
        label = str(result["mesh"]["tetrahedra"])+" tets"
        summary[label+" max residual"] = result["max_relative_residual"]
        for key in ("smooth", "s"):
            s = np.array(result[key+"_real"])+1j*np.array(result[key+"_imag"])
            _, tr, _ = network.analyze(f, s, result["z0_ohm"])
            if np.max(np.linalg.svd(s,compute_uv=False)) > 1.000001:
                raise ValueError("Nonpassive via result")
            if key == "smooth":
                baseline = tr["insertion_loss_dB"]
            else:
                curves[label] = dict(loss=tr["insertion_loss_dB"], rl=tr["return_loss_near_dB"],
                                     extra=tr["insertion_loss_dB"]-baseline, conversion=tr["Scd21_dB"])
            for i,hz in enumerate(f):
                rows.append([pitch,label,hz,"rough" if key=="s" else key,tr["insertion_loss_dB"][i],
                             tr["return_loss_near_dB"][i],tr["Scd21_dB"][i]])
    if len(curves) != len(pitches):
        raise ValueError("Mesh settings did not produce distinct meshes")
    with (out/"mesh.csv").open("w",newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["pitch_mm","mesh","Hz","metal","IL_dB","near_RL_dB","Scd21_dB"])
        writer.writerows(rows)
    charts = [dict(name=name, x=f/1e9, xunit="GHz", yunit="dB",
                   lines={label:v[key] for label,v in curves.items()})
              for key,name in [("loss","Differential insertion loss"),("rl","Near return loss"),
                               ("extra","Additional loss over smooth"),("conversion","Scd21")]]
    report.render(out/"report.html", "Differential via mesh sensitivity", summary, charts)


if __name__ == "__main__":
    run(Path("runs/via_roughness"))
