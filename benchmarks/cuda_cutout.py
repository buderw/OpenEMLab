"""End-to-end comparison on a synthetic multiport via field."""
import json
from pathlib import Path
from statistics import median
from time import perf_counter

import numpy as np
from emlab import cutout, hybrid


def main():
    case = json.loads(Path("examples/channels_3d.json").read_text())
    window = hybrid.expand(case["sections"][0], lanes=3)[1]
    window["nets"] = sum(window["nets"], [])
    window["frequency_hz"] = np.linspace(1e9, 6e9, 11).tolist()
    times = {"cpu": [], "cuda": []}
    reference = None
    worst = 0.
    for device in ("cpu", "cuda", "cuda", "cpu", "cpu", "cuda", "cuda", "cpu"):
        start = perf_counter()
        r = cutout.solve(dict(window, backend=device), bank=True)
        times[device].append(perf_counter()-start)
        s = np.array(r["s_real"])+1j*np.array(r["s_imag"])
        if reference is None:
            reference = s
        np.testing.assert_allclose(s, reference, atol=1e-8, rtol=1e-8)
        worst = max(worst, float(abs(s-reference).max()))
        print(device, times[device][-1], r["acceleration"], flush=True)
    print(json.dumps(dict(edges=r["mesh"]["free_edges"], max_complex_error=worst,
                          seconds=times, warm_speedup=median(times["cpu"][1:]) /
                          median(times["cuda"][1:]))))


if __name__ == "__main__":
    main()
