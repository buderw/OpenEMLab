"""Quasi-TEM model of a straight, symmetric edge-coupled PCB pair.

All inputs and approximations are documented in docs/PAIR.md. The transverse
electric problem uses bilinear FEM. The uniform line uses exp(+j omega t).
"""

from dataclasses import dataclass
import math

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve


_C = 299_792_458.0
_MU = 4e-7 * np.pi
_EPS = 1 / (_MU * _C**2)


def _number(spec, key, default=None, *, minimum=0.0, maximum=math.inf):
    x = spec.get(key, default)
    if (isinstance(x, bool) or not isinstance(x, (float, int))
            or not math.isfinite(x) or not minimum <= x <= maximum):
        raise ValueError(f"{key} must be a finite number in [{minimum}, {maximum}]")
    return float(x)


def _count(spec, key, default, low, high):
    x = spec.get(key, default)
    if isinstance(x, bool) or not isinstance(x, int) or not low <= x <= high:
        raise ValueError(f"{key} must be an integer in [{low}, {high}]")
    return x


def _frequencies(spec):
    if "frequency_hz" in spec:
        if any(k in spec for k in ("start_hz", "stop_hz", "points")):
            raise ValueError("Specify frequency_hz or a linear sweep, not both")
        samples = spec["frequency_hz"]
        if (not isinstance(samples, list) or not 1 <= len(samples) <= 100_000
                or any(isinstance(x, bool) or not isinstance(x, (float, int)) for x in samples)):
            raise ValueError("frequency_hz requires a list of 1 to 100000 numbers")
        f = np.asarray(samples, dtype=float)
    else:
        start = _number(spec, "start_hz", 0)
        stop = _number(spec, "stop_hz", 20e9)
        f = np.linspace(start, stop, _count(spec, "points", 401, 2, 100_000))
    if not np.isfinite(f).all() or f[0] < 0 or f[-1] > 1e15 or (np.diff(f) <= 0).any():
        raise ValueError("Frequencies must be finite, nonnegative, increasing and <= 1e15 Hz")
    return f


def _segment(size, h, n, *, outer=False):
    """Coordinates measured from the start, including the end but not the start."""
    if size == 0:
        return np.empty(0)
    if outer:
        # Smooth expansion allows the open boundary to be placed far away.
        growth = 1 + 3 / n
        count = math.ceil(math.log1p(size * 4 * n / h * (growth-1)) / math.log(growth))
        return size * np.expm1(np.arange(1, count+1) * math.log(growth)) / math.expm1(count * math.log(growth))
    count = max(n // 2, math.ceil(n * size / h))
    if count > 3000:
        raise ValueError("Excessive mesh aspect ratio. Reduce cells_per_height or check dimensions.")
    # Cluster nodes toward rectangle corners to resolve concentrated charge.
    u = np.arange(1, count+1) / count
    return size * (u - 0.85 * np.sin(2*np.pi*u) / (2*np.pi))


@dataclass
class _Mesh:
    x: np.ndarray
    y: np.ndarray
    signal: np.ndarray
    ground: np.ndarray
    signal_ds: np.ndarray
    ground_ds: np.ndarray
    cells: np.ndarray
    stiffness: np.ndarray
    dielectric: np.ndarray

    def assemble(self, er):
        material = np.where(self.dielectric, er, 1.0)
        k = self.stiffness * material[:, None, None]
        n = self.signal.size
        rows = np.broadcast_to(self.cells[:, :, None], k.shape)
        cols = np.broadcast_to(self.cells[:, None, :], k.shape)
        return sparse.coo_matrix((k.ravel(), (rows.ravel(), cols.ravel())), shape=(n,n)).tocsr()

    def field(self, matrix, odd):
        known = self.signal | self.ground
        if odd:
            known[:, 0] = True
        free = ~known.ravel()
        phi = self.signal.ravel().astype(float)
        phi[free] = spsolve(matrix[free][:, free], -(matrix @ phi)[free])
        charge = matrix @ phi
        # Each half-domain has one strip at 1 V. On the other half the strip
        # is at +/-1 V. Normalization here is per conductor, not per pair.
        cap = _EPS * float(charge[self.signal.ravel()].sum())
        if not math.isfinite(cap) or cap <= 0:
            raise ValueError("Nonpositive modal capacitance. Check geometry and mesh.")
        return cap, phi, charge.reshape(self.signal.shape)


def _dual_length(axis):
    lengths = np.diff(axis)
    return (np.r_[0, lengths] + np.r_[lengths, 0]) / 2


def _mesh(w, g, h, t, top, pad, n):
    a, b = _segment(g/2, h, n), _segment(w, h, n)
    c, d = _segment(h, h, n), _segment(t, h, n)
    x = np.r_[0, a, g/2 + b, g/2 + w + _segment(pad, h, n, outer=True)]
    y = np.r_[0, c, h + d, h + t + _segment(top or pad, h, n, outer=not top)]
    nx, ny = len(x), len(y)
    if nx*ny > 120_000:
        raise ValueError("Mesh exceeds 120000 half-section nodes. Reduce cells_per_height.")
    if min(np.diff(x).min(), np.diff(y).min()) < 1e-10 * h:
        raise ValueError("Degenerate mesh. Check dimensions.")
    signal = np.zeros((ny, nx), bool)
    ground = np.zeros_like(signal)
    signal_ds = np.zeros((ny, nx))
    ground_ds = np.zeros_like(signal_ds)
    left, right = len(a), len(a)+len(b)
    bottom, upper = len(c), len(c)+len(d)
    ix, iy = slice(left, right+1), slice(bottom, upper+1)
    signal[iy, ix] = True
    for j in (bottom, upper):
        signal_ds[j, ix] += _dual_length(x[ix])
    if t:
        for i in (left, right):
            signal_ds[iy, i] += _dual_length(y[iy])
    for j in ([0, -1] if top else [0]):
        ground[j, :] = True
        ground_ds[j, :] = _dual_length(x)

    # Exact element integrals for bilinear basis functions, corners ordered
    # lower left, lower right, upper right, upper left.
    ll = np.arange(nx*ny, dtype=np.int32).reshape(ny,nx)[:-1, :-1].ravel()
    cells = ll[:,None] + np.array([0, 1, nx+1, nx], dtype=np.int32)
    kx = np.array([[2,-2,-1,1], [-2,2,1,-1], [-1,1,2,-2], [1,-1,-2,2]])
    ky = np.array([[2,1,-1,-2], [1,2,-2,-1], [-1,-2,2,1], [-2,-1,1,2]])
    ratio = (np.diff(y)[:,None] / np.diff(x)[None,:]).reshape(-1,1,1)
    stiffness = (kx*ratio + ky/ratio) / 6
    dielectric = np.ones(len(ll), bool) if top else ll < bottom*nx
    return _Mesh(x, y, signal, ground, signal_ds, ground_ds, cells, stiffness, dielectric)


def _surface_factor(charge, ds):
    """Integral of squared normalized vacuum charge per unit contour length."""
    surface = ds > 0
    return float(np.sum(charge[surface]**2 / ds[surface]))


def _mode(mesh, vacuum, filled, odd, er, homogeneous, include_fields):
    cvac, v0, q0 = mesh.field(vacuum, odd)
    if homogeneous:
        cap, phi, participation = er * cvac, v0, 1.0
    else:
        cap, phi, _ = mesh.field(filled, odd) if er != 1 else (cvac, v0, q0)
        cells = mesh.cells[mesh.dielectric]
        v = phi[cells]
        energy = np.einsum("ni,nij,nj->", v, mesh.stiffness[mesh.dielectric], v)
        participation = float(np.clip(er * _EPS * energy / cap, 0, 1))
    external_l = 1 / (_C**2 * cvac)
    normalized = q0 * _EPS / cvac
    # The odd symmetry wall is virtual. Its corner reaction is not ground current.
    if odd:
        normalized[:, 0] = 0
    mode = {
        "c_f_per_m": cap,
        "c_vacuum_f_per_m": cvac,
        "l_external_h_per_m": external_l,
        "effective_er": cap / cvac,
        "impedance_ohm": math.sqrt(external_l / cap),
        "delay_s_per_m": math.sqrt(external_l * cap),
        "dielectric_participation": participation,
        "signal_surface_factor_per_m": _surface_factor(normalized, mesh.signal_ds),
        "ground_surface_factor_per_m": _surface_factor(normalized, mesh.ground_ds),
    }
    if include_fields:
        mode["potential_v"] = phi.reshape(mesh.signal.shape).tolist()
    return mode


def _relative_eps(spec, er, tan_delta, f):
    """Complex dielectric constant relative to its real part at the reference."""
    model = spec.get("dielectric_model", "constant")
    if model == "constant":
        if any(k in spec for k in ("reference_hz", "relaxation_low_hz", "relaxation_high_hz")):
            raise ValueError("Dielectric reference and relaxation limits require dielectric_model=wideband")
        return np.full(f.shape, 1 - 1j*tan_delta)
    if model != "wideband":
        raise ValueError("dielectric_model must be constant or wideband")
    low = _number(spec, "relaxation_low_hz", 1e3, minimum=1e-6, maximum=1e18)
    high = _number(spec, "relaxation_high_hz", 1e12, minimum=1e-6, maximum=1e18)
    ref = _number(spec, "reference_hz", 1e9, minimum=1e-6, maximum=1e18)
    if not low < ref < high:
        raise ValueError("Require relaxation_low_hz < reference_hz < relaxation_high_hz")
    # A continuum of Debye relaxations uniform in log frequency. At the
    # reference frequency the normalized response is exactly 1 - j*tan_delta.
    reference = np.log((high + 1j*ref)/(low + 1j*ref))
    if reference.imag >= 0:
        raise ValueError("Relaxation limits must be sufficiently separated")
    slope = -tan_delta/reference.imag
    high_limit = 1 - slope * reference.real
    if er*high_limit < 1:
        raise ValueError("Wideband fit gives high-frequency relative permittivity below 1")
    return high_limit + slope*np.log((high + 1j*f)/(low + 1j*f))


def _line(mode, f, length, z0, rho, area, relative_eps):
    omega = 2*np.pi*f
    z = 1j*omega*mode["l_external_h_per_m"]
    if rho:
        rs = np.sqrt(np.pi * f * _MU * rho)
        rdc = rho / area
        skin = rs * mode["signal_surface_factor_per_m"]
        # Smooth approximation between uniform DC current and skin effect.
        z += np.sqrt(rdc**2 + 2j*skin**2)
        z += (1+1j) * rs * mode["ground_surface_factor_per_m"]
    dispersive_c = mode["c_f_per_m"] * (1 + mode["dielectric_participation"] * (relative_eps - 1))
    y = 1j * omega * dispersive_c
    # Scaled ABCD to avoid overflow for long, lossy lines and singularities
    # in sqrt(Z/Y) at DC. expm1 also keeps short lines well conditioned.
    gamma = np.sqrt(z*y)
    a = gamma * length
    through = np.exp(-a)
    scaled_sinh = np.full_like(a, length)
    np.divide(-np.expm1(-2*a), 2*gamma, out=scaled_sinh, where=gamma != 0)
    denominator = 1 + through**2 + (z/z0 + y*z0) * scaled_sinh
    reflection = (z/z0 - y*z0) * scaled_sinh / denominator
    transmission = 2 * through / denominator
    mode["r_ohm_per_m"] = z.real.tolist()
    mode["x_ohm_per_m"] = z.imag.tolist()
    mode["g_s_per_m"] = y.real.tolist()
    mode["c_at_frequency_f_per_m"] = dispersive_c.real.tolist()
    mode["alpha_np_per_m"] = gamma.real.tolist()
    mode["beta_rad_per_m"] = gamma.imag.tolist()
    return reflection, transmission


def solve(spec: dict) -> dict:
    """Return the 4x4 power-wave S matrix at each frequency, in near +,- / far +,- order."""
    if not isinstance(spec, dict):
        raise ValueError("Expected a pair specification object")
    kind = spec.get("kind", "microstrip")
    if kind not in ("microstrip", "stripline"):
        raise ValueError("kind must be microstrip or stripline")
    if kind == "microstrip" and "top_height_mm" in spec:
        raise ValueError("top_height_mm applies to stripline only")
    def dimension(key):
        return _number(spec, key, minimum=1e-6, maximum=1e6) * 1e-3
    w, g, h = dimension("width_mm"), dimension("gap_mm"), dimension("height_mm")
    t = _number(spec, "thickness_mm", maximum=1e6)*1e-3
    length = dimension("length_mm")
    top = (dimension("top_height_mm") if "top_height_mm" in spec else h) if kind == "stripline" else 0
    er = _number(spec, "er", minimum=1, maximum=1000)
    tan_delta = _number(spec, "tan_delta", 0, maximum=1)
    rho = _number(spec, "rho_ohm_m", 1.724e-8, maximum=1)
    if t == 0 and rho:
        raise ValueError("A zero-thickness trace requires rho_ohm_m=0")
    z0 = _number(spec, "z0_ohm", 50, minimum=1e-6, maximum=1e6)
    n = _count(spec, "cells_per_height", 16, 4, 128)
    padding = _number(spec, "padding_heights", 10, minimum=2, maximum=100)
    include_fields = spec.get("include_fields", False)
    if not isinstance(include_fields, bool):
        raise ValueError("include_fields must be boolean")
    f = _frequencies(spec)
    relative_eps = _relative_eps(spec, er, tan_delta, f)

    mesh = _mesh(w, g, h, t, top, padding*h, n)
    vacuum = mesh.assemble(1.0)
    filled = mesh.assemble(er) if not top and er != 1 else None
    modes = {name: _mode(mesh, vacuum, filled, name == "odd", er, bool(top), include_fields)
             for name in ("even", "odd")}
    even, odd = modes["even"], modes["odd"]
    re, te = _line(even, f, length, z0, rho, w*t, relative_eps)
    ro, to = _line(odd, f, length, z0, rho, w*t, relative_eps)
    # Power-normalized sum and difference rotation at each end.
    s = np.empty((len(f), 4, 4), complex)
    for i in range(4):
        s[:, i, i] = (re + ro)/2
        s[:, i, i ^ 1] = (re - ro)/2
        s[:, i, i ^ 2] = (te + to)/2
        s[:, i, i ^ 3] = (te - to)/2
    if not np.isfinite(s).all():
        raise ValueError("Invalid S parameters. Check dimensions, material and sweep.")
    warnings = ["Uniform symmetric quasi-TEM section. Excludes transitions, skew, mode conversion and radiation."]
    if rho:
        warnings.append("Smooth-conductor loss estimate. No roughness or finite DC ground resistance.")
    if tan_delta and spec.get("dielectric_model") != "wideband":
        warnings.append("Constant loss tangent with fixed permittivity. Use a dispersive model for broadband timing.")
    elif tan_delta and kind == "microstrip":
        warnings.append("Wideband microstrip capacitance uses fixed electric field participation at reference frequency.")
    if len(f) > 1 and np.max(np.diff(f))*length*max(m["delay_s_per_m"] for m in modes.values()) >= 0.4:
        warnings.append("Frequency step risks phase aliasing. Increase sweep resolution before evaluating delay.")
    if max(h, top, w, g, t) * f[-1] * math.sqrt(er) / _C > 0.1:
        warnings.append("A transverse dimension exceeds one tenth of a dielectric wavelength. Check with full wave.")
    return {
        "frequency_hz": f.tolist(),
        "s_real": s.real.tolist(),
        "s_imag": s.imag.tolist(),
        "z0_ohm": z0,
        "port_order": ["near+", "near-", "far+", "far-"],
        "impedance_diff_ohm": 2*odd["impedance_ohm"],
        "impedance_common_ohm": even["impedance_ohm"]/2,
        "delay_diff_s": length*odd["delay_s_per_m"],
        "delay_common_s": length*even["delay_s_per_m"],
        "modes": modes,
        "mesh": {"x_mm": (mesh.x*1e3).tolist(), "y_mm": (mesh.y*1e3).tolist(),
                 "nodes_half_section": mesh.signal.size},
        "warnings": warnings,
    }
