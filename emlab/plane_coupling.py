"""Reciprocal series coupling of terminal currents into an external plane pair."""
import numpy as np
from . import planes


def impedance(config, f, n):
    if not isinstance(config,dict) or set(config)!={"plane","incidence"}:
        raise ValueError("plane_coupling needs plane settings and a signed incidence matrix.")
    p = config["plane"]
    m = np.asarray(config["incidence"],float)
    if m.shape != (len(p["ports"]),n) or not np.isfinite(m).all() or not m.any():
        raise ValueError("Supply a finite nonzero plane contact by terminal incidence matrix.")
    _,z,info = planes.solve(p,return_z=True,grid=f)
    if not np.isfinite(z).all() or info["residual"]>1e-7:
        raise ValueError("Unresolved cavity response.")
    series = m.T@z@m
    info.update(incidence=m.tolist(),peak_series_ohm=float(abs(series).max()))
    return series,info


def connect(s,z,z0):
    # Vext = Vlocal + Zseries I. Solve using waves to allow ideal throughs
    # and open terminals without inverting a singular I-S.
    eye = np.eye(s.shape[-1])
    drop = z@(eye-s)/(2*z0)
    result = np.linalg.solve((eye+drop).swapaxes(-1,-2),(s+drop).swapaxes(-1,-2))
    if not np.isfinite(result).all():
        raise ValueError("Nonfinite plane network connection.")
    return result.swapaxes(-1,-2)
