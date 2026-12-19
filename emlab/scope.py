"""Golden waveform regression with piecewise-linear interpolation."""
import csv
import numpy as np
from . import report


def _read(item, channels):
    with open(item["file"],encoding="utf-8-sig",newline="") as stream:
        reader = csv.reader(stream)
        header = next(reader,[])
        if not header or header[0]!="time_ps" or len(set(header))!=len(header):
            raise ValueError("Expected unique CSV headings beginning with time_ps")
        a = np.asarray(list(reader),float)
    if a.ndim!=2 or a.shape[1]!=len(header) or len(a)<2 or not np.isfinite(a).all() or np.any(np.diff(a[:,0])<=0):
        raise ValueError("Expected increasing finite waveform samples")
    return a[:,0], {k:a[:,header.index(k)] for k in channels}


def solve(spec, out=None):
    limits = spec["absolute_limits"]
    if not limits or "time_ps" in limits or any(not np.isfinite(v) or v<0 for v in limits.values()):
        raise ValueError("Specify nonnegative signal limits")
    t, golden = _read(spec["golden"],limits)
    runs, charts = {}, []
    for case in spec["runs"]:
        name = case["name"]
        if not name or name in runs:
            raise ValueError("Use unique run names")
        u, signals = _read(case,limits)
        if u[0]>t[0] or u[-1]<t[-1]:
            raise ValueError("Run must cover golden interval")
        grid = np.union1d(t,u[(u>=t[0]) & (u<=t[-1])])
        runs[name] = {}
        for k, limit in limits.items():
            a = np.interp(grid,t,golden[k])
            b = np.interp(grid,u,signals[k])
            d = b-a
            # Integrate squared linear error exactly between all source knots.
            rms = np.sqrt(np.diff(grid)@(d[:-1]**2+d[:-1]*d[1:]+d[1:]**2)/(3*(t[-1]-t[0])))
            i = abs(d).argmax()
            runs[name][k] = dict(max_abs=float(abs(d[i])),peak_ps=float(grid[i]),
                                 rms=float(rms),passed=bool(abs(d[i])<=limit))
            charts.append(dict(name=f"{name} / {k}", x=grid.tolist(), xunit="ps", yunit=k,
                               lines=dict(golden=a.tolist(),candidate=b.tolist(),error=d.tolist())))
    if not runs:
        raise ValueError("Provide candidate waveforms")
    failed = sum(not v["passed"] for r in runs.values() for v in r.values())
    result = dict(headline=f"{failed} waveform checks failed",failed=failed,runs=runs,limits=limits)
    if out:
        report.render(out/"report.html","Golden waveform comparison",result,charts)
    return result
