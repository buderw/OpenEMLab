"""Reciprocal coupling between an air TEM harness and a plane wave over PEC."""
import csv
from pathlib import Path

import numpy as np

from . import cable, report


def _directions(spec):
    angles = np.array([spec[k] for k in ("azimuth_deg", "elevation_deg", "polarization_deg")], float)
    if angles.shape != (3,) or not np.isfinite(angles).all() or not 0 <= angles[1] <= 90:
        raise ValueError("Use finite angles with elevation in [0,90] degrees")
    az, el, pol = np.deg2rad(angles)
    horizontal = np.array([-np.sin(az), np.cos(az), 0.])
    vertical = np.array([-np.cos(az)*np.sin(el), -np.sin(az)*np.sin(el), np.cos(el)])
    return np.cross(horizontal, vertical), np.cos(pol)*horizontal + np.sin(pol)*vertical


def _integral(angle):
    """Integral from zero to one of exp(j angle t), stable at grazing incidence."""
    return np.exp(.5j*angle)*np.sinc(angle/(2*np.pi))


def _moment(k, length, y, h, z, rs, rl, n):
    """Integrated image-extended current vectors per unit Thevenin source."""
    # I(x) = A exp(-jkx) - B exp(jkx). Each column excites one source.
    phase = np.exp(-1j*k*length)
    system = np.block([[z+rs, z-rs], [(z-rl)*phase, (z+rl)/phase]])
    a, b = np.split(np.linalg.solve(system, np.eye(len(system))), 2)
    current0 = a-b
    current1 = phase*a-b/phase
    along = length*(a*_integral(k*length*(n[0]-1)) - b*_integral(k*length*(n[0]+1)))
    transverse = np.exp(1j*k*n[1]*y)
    # Opposite horizontal image and parallel vertical images at both end pins.
    mx = (transverse*2j*np.sin(k*n[2]*h)) @ along
    mz = (transverse*2*h*np.sinc(k*n[2]*h/np.pi)) @ (
        current0 - np.exp(1j*k*n[0]*length)*current1)
    return np.stack([mx, np.zeros_like(mx), mz])


def solve(spec, out=None):
    n, polarization = _directions(spec)
    length, distance, field, drive, limit = [
        cable._number(spec[k]) for k in ("length_m", "distance_m", "incident_V_m",
                                         "drive_V", "pickup_limit_V")]
    wires = spec["wires"]
    if not 1 <= len(wires) <= 8:
        raise ValueError("Use 1..8 wires")
    names = [w["name"] for w in wires]
    if not all(isinstance(v, str) and v.strip() for v in names) or len(set(names)) != len(names):
        raise ValueError("Use unique wire names")
    source = names.index(spec["drive"])
    labels = [side+" "+name for side in ("Near", "Far") for name in names]
    resistances = np.array([cable._number(w[key]) for key in ("source_ohm", "load_ohm") for w in wires])
    rs, rl = map(np.diag, np.split(resistances, 2))
    f = np.asarray(spec["frequency_hz"], float)
    if f.ndim != 1 or not 2 <= len(f) <= 2001 or not np.isfinite(f).all() or f[0] <= 0 or np.any(np.diff(f) <= 0):
        raise ValueError("Use 2..2001 increasing positive frequencies")
    if spec.get("er", 1) != 1:
        raise ValueError("Air only")
    cap, error, asym = cable._section(wires, 1., spec.get("panels", 32))
    z = np.linalg.inv(cap)/cable.C0
    # Cable section's x coordinate is lateral, mapped to global y.
    y = np.array([w["x_mm"] for w in wires])*1e-3
    h = np.array([w["height_mm"] for w in wires])*1e-3
    k = 2*np.pi*f/cable.C0
    moments = np.array([_moment(beta, length, y, h, z, rs, rl, n) for beta in k])
    # Reaction with each unit test source gives the induced terminal current.
    voltage = -field*resistances*np.einsum("i,fip->fp", polarization, moments)
    emitted = drive*moments[:, :, source]
    emitted -= (emitted@n)[:, None]*n
    emitted *= (-1j*k*cable.MU0*cable.C0*np.exp(-1j*k*distance)/(4*np.pi*distance))[:, None]
    strength = np.linalg.norm(emitted, axis=1)
    peak = abs(voltage).max()
    i, j = np.unravel_index(abs(voltage).argmax(), voltage.shape)
    width = np.hypot(np.ptp(y), 2*max(h))
    diameter = np.hypot(length, width)
    minimum = max(cable.C0/f[0], 2*diameter**2*f[-1]/cable.C0, 5*diameter)
    warnings = ["Linear lossless air TEM, ideal infinite ground and short end pins. "
                "No enclosure, radiation feedback or finite board edges. Sampled directions and frequencies only."]
    if distance < minimum:
        warnings.append("Observation distance below far-field screening range. Treat fields as asymptotic extrapolation.")
    if width*f[-1]/cable.C0 > .1 or length < 5*max(h):
        warnings.append("Large transverse dimensions or short run. TEM and pin approximations may be inaccurate.")
    if error > .005 or asym > .001:
        warnings.append("Refine the cable boundary panels.")
    result = dict(headline=f"{labels[j]} pickup {peak*1e3:.4g} mV", peak_pickup_V=float(peak),
                  worst_terminal=labels[j], worst_frequency_Hz=float(f[i]), margin_V=float(limit-peak),
                  peak_by_terminal_V=dict(zip(labels, abs(voltage).max(axis=0).tolist())),
                  peak_emission_V_m=float(strength.max()), emission_peak_Hz=float(f[strength.argmax()]),
                  recommended_distance_m=float(minimum), boundary_error_V=error, warnings=warnings)
    if out is not None:
        out = Path(out)
        with (out/"sweep.csv").open("w", newline="", encoding="utf-8") as stream:
            writer = csv.writer(stream)
            columns = [label+"_V" for label in labels] + ["E"+a+"_V_m" for a in "xyz"]
            writer.writerow(["frequency_Hz"]+[key+"_"+part for key in columns for part in ("real", "imag")])
            for hz, row in zip(f, np.hstack((voltage, emitted))):
                writer.writerow([hz]+[v for zval in row for v in (zval.real, zval.imag)])
        charts = [dict(name="Plane wave pickup", x=f, xunit="Hz", yunit="mV",
                       lines={**dict(zip(labels, abs(voltage.T)*1e3)), "Limit": np.full_like(f, limit*1e3)}),
                  dict(name="Driven far field", x=f, xunit="Hz", yunit="uV/m",
                       lines={"Total": strength*1e6, "Co-polar": abs(emitted@polarization)*1e6})]
        report.render(out/"report.html", "Wire susceptibility and radiation", result, charts)
    return result
