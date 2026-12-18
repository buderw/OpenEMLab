"""Compare direct and reduced sweeps on the same synthetic systems."""
import json
from pathlib import Path
from time import perf_counter

import numpy as np

from emlab import cutout, network, report


def run(out):
    out.mkdir(parents=True, exist_ok=True)
    f = np.linspace(2e9, 9e9, 31)
    results = dict(frequency_hz=f.tolist(), studies={})
    charts = []
    for name in ("port_control", "transition"):
        config = json.loads(Path(f"examples/{name}.json").read_text())
        study = results["studies"][name] = {}
        samples = {}
        for method in ("auto", "recycled"):
            start = perf_counter()
            data = cutout.solve(dict(config, frequency_hz=f.tolist(), factorization=method))
            study[method] = dict(elapsed_s=perf_counter()-start, residual=data["max_relative_residual"],
                                 recycling=data.get("recycling"))
            samples[method] = np.asarray(data["s_real"])+1j*np.asarray(data["s_imag"])
        errors = abs(samples["auto"]-samples["recycled"]).max(axis=(1,2))
        study["max_complex_error"] = float(errors.max())
        study["speedup"] = study["auto"]["elapsed_s"]/study["recycled"]["elapsed_s"]
        charts.append(dict(name=name+" · worst complex error", x=f/1e9, xunit="GHz",
                           yunit="magnitude", lines={"All coefficients":errors}))
        modes = {key:network.T@s@network.T.T for key,s in samples.items()}
        for row, label in enumerate(("Sdd11", "Sdd21")):
            charts.append(dict(name=name+" · "+label, x=f/1e9, xunit="GHz", yunit="dB",
                               lines={key:network.db(s[:,row,0]) for key,s in modes.items()}))
    report.render(out/"report.html","Direct and reduced Maxwell sweeps",results,charts)
    (out/"summary.json").write_text(json.dumps(results,indent=2,allow_nan=False),encoding="utf8")
    return results


if __name__=="__main__":
    for name, data in run(Path("runs/recycle_benchmark"))["studies"].items():
        print(name, data["speedup"], data["max_complex_error"])
