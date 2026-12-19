"""Periodic two-material effective-permittivity routing screen."""
import numpy as np
from . import report
from .dc import _positive


def solve(spec, out=None):
    pitch, width, spacing, length, glass, resin = [
        _positive(spec[k], k) for k in ("pitch_mm","yarn_mm","spacing_mm","length_mm",
                                       "yarn_effective_er","resin_effective_er")]
    count = spec.get("offset_samples",128)
    angles = np.asarray(spec["angles_deg"],float)
    if (width>=pitch or type(count)!=int or not 2<=count<=4096 or angles.ndim!=1
            or not 1<=len(angles)<=256 or not np.all(np.isfinite(angles))
            or np.any(abs(angles)>90) or np.any(np.diff(angles)<=0)):
        raise ValueError("Check yarn width, offset count and increasing angles within +/-90 degrees")
    x = np.arange(count)*pitch/count

    def integral(u):
        n,r = np.divmod(u,pitch)
        return n*width+np.minimum(r,width)

    rows = []
    for angle in angles:
        a = np.deg2rad(angle)
        dx = length*np.sin(a)
        paths = np.stack([x,x+spacing*np.cos(a)])
        fraction = ((paths%pitch < width).astype(float) if abs(dx)<pitch*1e-10
                    else (integral(paths+dx)-integral(paths))/dx)
        skew = length*(fraction[0]-fraction[1])*(np.sqrt(glass)-np.sqrt(resin))/.299792458
        rows.append(dict(angle_deg=float(angle),worst_ps=float(abs(skew).max()),
                         rms_ps=float(np.sqrt(np.mean(skew**2))),skew_ps=skew.tolist()))
    best = min(rows,key=lambda r:r["worst_ps"])
    result = dict(headline=f'{best["angle_deg"]:g} deg best sampled angle',
                  best_deg=best["angle_deg"],worst_at_best_ps=best["worst_ps"],
                  offsets_mm=x.tolist(),angles=rows,
                  warnings=["Parallel periodic bands and line centers. Use effective path permittivities."])
    if out:
        report.render(out/"report.html","Weave skew",result,[
            dict(name="Absolute skew over offset",x=angles.tolist(),xunit="deg",yunit="ps",
                 lines={k:[r[k] for r in rows] for k in ("worst_ps","rms_ps")}),
            dict(name="Signed pair skew",x=x.tolist(),xunit="mm",yunit="ps",
                 lines={f'{r["angle_deg"]} deg':r["skew_ps"] for r in rows[:12]})])
    return result
