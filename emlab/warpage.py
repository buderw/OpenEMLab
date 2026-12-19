"""Small-deflection equibiaxial free plate with sequential stress-free bonding."""
import numpy as np
from . import report
from .dc import _positive


def stiffness(lo, hi, m):
    return m*np.array([[hi-lo,(hi**2-lo**2)/2],[(hi**2-lo**2)/2,(hi**3-lo**3)/3]])


def solve(spec, out=None):
    w, h = [_positive(x, "span") for x in spec["size_mm"]]
    # Strain at height z (mm) is e + z*k. Newly added layers inherit this shape.
    state = np.zeros(2)
    layers, history = [], []
    top = 0.
    for step in spec["steps"]:
        temp = float(step["temperature_C"])
        if not np.isfinite(temp):
            raise ValueError("Invalid temperature")
        if layers and step.get("bond"):
            # Equilibrate the old stack at bonding temperature before deposition.
            rhs = np.zeros(2)
            for _, lo, hi, m, alpha, base, strain in layers:
                rhs += stiffness(lo, hi, m) @ (strain+[alpha*(temp-base),0])
            state = np.linalg.solve(a,rhs)
        for layer in step.get("bond", []):
            nu = float(layer["poisson"])
            alpha = float(layer["cte_ppm_K"])*1e-6
            if not -1 < nu < .5 or not np.isfinite(alpha):
                raise ValueError("Invalid material")
            modulus = _positive(layer["E_GPa"],"modulus")*1000/(1-nu)
            end = top + _positive(layer["mm"],"thickness")
            layers.append((layer["name"], top, end, modulus, alpha, temp, state.copy()))
            top = end
        if not layers:
            raise ValueError("Bond at least one ply in the initial step")
        a, b = np.zeros((2,2)), np.zeros(2)
        stress = []
        for name, lo, hi, m, alpha, base, strain in layers:
            ke = stiffness(lo, hi, m)
            free = strain + [alpha*(temp-base),0]
            a += ke
            b += ke@free
            stress.append((name, m, lo, hi, free))
        state = np.linalg.solve(a,b)
        faces = [dict(name=name, bottom_MPa=float(m*([1,lo]@(state-free))),
                      top_MPa=float(m*([1,hi]@(state-free)))) for name,m,lo,hi,free in stress]
        history.append(dict(temperature_C=temp, curvature_per_m=float(1000*state[1]),
                            corner_um=float(1000*state[1]*(w*w+h*h)/8), plies=faces,
                            peak_MPa=max(abs(f[k]) for f in faces for k in ("bottom_MPa","top_MPa"))))
    if not history:
        raise ValueError("No thermal stages")
    peak = max(abs(s["corner_um"]) for s in history)
    result = dict(headline=f"{peak:.2f} um max corner bow", max_abs_corner_um=peak,
                  max_abs_stress_MPa=max(s["peak_MPa"] for s in history), stages=history,
                  warnings=["Uniform temperature and free edges. Linear elastic isotropic full-area layers."])
    if out:
        report.render(out/"report.html","Assembly warpage",result,[
            dict(name=name,x=list(range(1,len(history)+1)),xunit="stage",yunit=unit,
                 lines={name:[s[key] for s in history]})
            for key,name,unit in [("corner_um","Signed corner bow","um"),("peak_MPa","Peak face stress","MPa")]])
    return result
