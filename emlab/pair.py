"""Quasi-TEM model of a straight, symmetric edge-coupled PCB pair.

All inputs and approximations are documented in docs/PAIR.md. The transverse
electric problem uses bilinear FEM. The uniform line uses exp(+j omega t).
"""

from dataclasses import dataclass
import math

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve

from . import materials
from .materials import _number


_C = 299_792_458.0
_MU = 4e-7 * np.pi
_EPS = 1 / (_MU * _C**2)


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
    layer_indices: np.ndarray

    def assemble(self, er):
        material = er[self.layer_indices]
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


def _mesh(w, g, stack, pad, n, clearance=None):
    h, top = stack.h, stack.top
    a, b = _segment(g/2, h, n), _segment(w, h, n)
    outer = _segment(pad, h, n, outer=True)
    if clearance is not None:
        if clearance >= min(g/2,pad):
            raise ValueError("Ground clearance must leave room for central and outer ground rails.")
        slot = _segment(clearance,h,n)
        inner = g/2-clearance
        a = np.r_[inner-_segment(inner,h,n,outer=True)[::-1][1:],inner,inner+slot]
        outer = np.r_[slot,clearance+_segment(pad-clearance,h,n,outer=True)]
    x = np.r_[0, a, g/2 + b, g/2 + w + outer]
    y = [0.0]
    row_material = []
    bottom = upper = 0
    for i,layer in enumerate(stack.layers):
        depth = layer["thickness_mm"]*1e-3
        grid = _segment(depth, h, n, outer=layer["id"]=="air")
        y.extend(y[-1] + grid)
        row_material.extend([i]*len(grid))
        if layer["id"].startswith("below_"):
            bottom = upper = len(y)-1
        elif layer["id"] == "gap":
            upper = len(y)-1
    y = np.array(y)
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
    ix, iy = slice(left, right+1), slice(bottom, upper+1)
    signal[iy, ix] = True
    for j in (bottom, upper):
        signal_ds[j, ix] += _dual_length(x[ix])
    if upper > bottom:
        for i in (left, right):
            signal_ds[iy, i] += _dual_length(y[iy])
    for j in ([0, -1] if top else [0]):
        ground[j, :] = True
        ground_ds[j, :] = _dual_length(x)

    if clearance is not None:
        # Rails terminate at the symmetry and truncation planes. Only the
        # inward-facing edges and the horizontal foil surfaces carry current.
        for edge,span in ((left-len(slot),slice(0,left-len(slot)+1)),
                          (right+len(slot),slice(right+len(slot),None))):
            ground[iy,span] = True
            for j in (bottom,upper):
                ground_ds[j,span] += _dual_length(x[span])
            if upper > bottom:
                ground_ds[iy,edge] += _dual_length(y[iy])

    # Exact element integrals for bilinear basis functions, corners ordered
    # lower left, lower right, upper right, upper left.
    ll = np.arange(nx*ny, dtype=np.int32).reshape(ny,nx)[:-1, :-1].ravel()
    cells = ll[:,None] + np.array([0, 1, nx+1, nx], dtype=np.int32)
    kx = np.array([[2,-2,-1,1], [-2,2,1,-1], [-1,1,2,-2], [1,-1,-2,2]])
    ky = np.array([[2,1,-1,-2], [1,2,-2,-1], [-1,-2,2,1], [-2,-1,1,2]])
    ratio = (np.diff(y)[:,None] / np.diff(x)[None,:]).reshape(-1,1,1)
    stiffness = (kx*ratio + ky/ratio) / 6
    indices = np.repeat(row_material, nx-1)
    return _Mesh(x, y, signal, ground, signal_ds, ground_ds, cells, stiffness, indices)


def _surface_factor(charge, ds):
    """Integral of squared normalized vacuum charge per unit contour length."""
    surface = ds > 0
    return float(np.sum(charge[surface]**2 / ds[surface]))


def _mode(mesh, vacuum, filled, odd, stack, include_fields):
    cvac, v0, q0 = mesh.field(vacuum, odd)
    if filled is None:
        cap, phi = float(stack.er[0])*cvac, v0
    else:
        cap, phi, _ = mesh.field(filled, odd)
    # Element energies give d ln(C) / d ln(er_i) for small perturbations.
    # Subtract a local constant to avoid cancellation inside equipotentials.
    v = phi[mesh.cells] - phi[mesh.cells[:, :1]]
    energy = np.einsum("ni,nij,nj->n", v, mesh.stiffness, v)
    by_layer = np.bincount(mesh.layer_indices, weights=energy) * stack.er
    fractions = by_layer / by_layer.sum()
    participants = {layer["id"]:float(p) for layer,p in zip(stack.layers, fractions)}
    participation = 1.0 - sum(participants[p["id"]] for p in stack.layers if p.get("open_air"))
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
        "layer_participation": participants,
        "signal_surface_factor_per_m": _surface_factor(normalized, mesh.signal_ds),
        "ground_surface_factor_per_m": _surface_factor(normalized, mesh.ground_ds),
    }
    # Allocate corner reactions by the incident dual contour lengths.
    rows,cols=np.nonzero(mesh.signal)
    left,right=cols.min(),cols.max()
    dx=_dual_length(mesh.x[left:right+1])
    density=np.divide(normalized,mesh.signal_ds,out=np.zeros_like(normalized),where=mesh.signal_ds>0)
    bottom,upper=rows.min(),rows.max()
    factors={name:float(np.sum(dx*density[j,left:right+1]**2))
             for j,name in ((bottom,"trace_bottom"),(upper,"trace_top"))}
    factors["trace_sides"]=max(0.,mode["signal_surface_factor_per_m"]-sum(factors.values()))
    factors["plane_lower"]=_surface_factor(normalized[0],mesh.ground_ds[0])
    if stack.top:
        factors["plane_upper"]=_surface_factor(normalized[-1],mesh.ground_ds[-1])
    if np.any(mesh.ground[bottom]):
        factors["rail"]=_surface_factor(normalized[bottom:upper+1],mesh.ground_ds[bottom:upper+1])
    mode["face_factor_per_m"]=factors
    if include_fields:
        mode["potential_v"] = phi.reshape(mesh.signal.shape).tolist()
    return mode


def _line(mode, f, length, z0, rho, area, stack, face_z):
    omega = 2*np.pi*f
    z = 1j*omega*mode["l_external_h_per_m"]
    if rho:
        rs = np.sqrt(np.pi * f * _MU * rho)
        rdc = rho / area
        skin = rs * mode["signal_surface_factor_per_m"]
        # Smooth approximation between uniform DC current and skin effect.
        z += np.sqrt(rdc**2 + 2j*skin**2)
        for name,weight in mode["face_factor_per_m"].items():
            z += face_z[name]*weight
    dispersive_c = mode["c_f_per_m"] * stack.effective_response(mode["layer_participation"])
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


def synthesize(spec):
    """Find nominal differential width within supplied manufacturing bounds."""
    from scipy.optimize import brentq
    setup=dict(spec)
    goal=setup.pop("synthesize")
    target=_number(goal,"target_ohm",minimum=.001)
    lo=_number(goal,"min_width_mm",minimum=1e-6)
    hi=_number(goal,"max_width_mm",minimum=1e-6)
    if lo>=hi:
        raise ValueError("Provide increasing width bounds.")
    trace=[]
    def error(width):
        r=solve(dict(setup,width_mm=width,include_fields=False))
        value=r["impedance_diff_ohm"]
        trace.append([float(width),value])
        return value-target
    if error(lo)*error(hi)>0:
        raise ValueError(f"Target outside endpoint impedances {trace[0][1]:.3f} and {trace[1][1]:.3f} ohm.")
    width=brentq(error,lo,hi,xtol=1e-8,maxiter=40)
    result=solve(dict(setup,width_mm=width))
    residual=result["impedance_diff_ohm"]-target
    if abs(residual)>.05:
        raise ValueError("Width search exceeded 0.05 ohm numerical tolerance. Refine the cross-section mesh.")
    result["synthesis"]=dict(target_ohm=target,width_mm=width,residual_ohm=residual,
                             evaluated_width_mm_and_ohm=trace)
    result["warnings"].append("Nominal width synthesis holds edge gap fixed. Round to manufacturing limits and recheck the stackup.")
    return result


def solve(spec: dict) -> dict:
    """Return the 4x4 power-wave S matrix at each frequency, in near +,- / far +,- order."""
    if not isinstance(spec, dict):
        raise ValueError("Expected a pair specification object")
    if "synthesize" in spec:
        return synthesize(spec)
    kind = spec.get("kind", "microstrip")
    if kind not in ("microstrip", "stripline"):
        raise ValueError("kind must be microstrip or stripline")
    if kind == "microstrip" and "top_height_mm" in spec:
        raise ValueError("top_height_mm applies to stripline only")
    def dimension(key):
        return _number(spec, key, minimum=1e-6, maximum=1e6) * 1e-3
    w, g = dimension("width_mm"), dimension("gap_mm")
    t = _number(spec, "thickness_mm", maximum=1e6)*1e-3
    length = dimension("length_mm")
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
    stack = materials.stack(spec, t, f, padding)
    h, top = stack.h, stack.top
    trace = spec.get("trace_roughness", {"model":"smooth"})
    plane = spec.get("plane_roughness", {"model":"smooth"})
    overrides=spec.get("face_roughness",{})
    faces=["trace_bottom","trace_top","trace_sides","plane_lower"]+(["plane_upper"] if top else [])
    clearance=None
    if "ground_clearance_mm" in spec:
        clearance=dimension("ground_clearance_mm")
        faces.append("rail")
    if not isinstance(overrides,dict) or set(overrides)-set(faces) or (overrides and (not t or not rho)):
        raise ValueError("Check face names, finite trace thickness and positive resistivity.")
    face_z={}
    for name in faces:
        if name.startswith("trace"):
            face_z[name]=np.sqrt(np.pi*f*_MU*rho)*materials.roughness(overrides.get(name,trace),f,rho)
        else:
            face_z[name]=materials.surface_impedance(overrides.get(name,plane),f,rho)
    mesh = _mesh(w, g, stack, padding*h, n, clearance)
    vacuum = mesh.assemble(np.ones_like(stack.er))
    filled = mesh.assemble(stack.er) if np.ptp(stack.er) else None
    modes = {name: _mode(mesh, vacuum, filled, name == "odd", stack, include_fields)
             for name in ("even", "odd")}
    even, odd = modes["even"], modes["odd"]
    re, te = _line(even, f, length, z0, rho, w*t, stack, face_z)
    ro, to = _line(odd, f, length, z0, rho, w*t, stack, face_z)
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
    if clearance is not None:
        warnings.append("Coplanar rails are continuously grounded. Via pitch and rail resonances are excluded.")
    if "route_metadata" in spec:
        warnings.extend(spec["route_metadata"].get("warnings", []))
    if rho:
        warnings.append("Conductor loss uses vacuum field weighting. Ground planes have zero DC resistance.")
    if any(v.get("model") in ("gradient","groiss") for v in [trace,plane,*overrides.values()]):
        warnings.append("Thick foil boundary approximation. Check gradient resolution and use Groiss for frequency-domain screening only.")
    if "hammerstad" in (trace["model"],plane["model"]) or any(v["model"]=="hammerstad" for v in overrides.values()):
        warnings.append("Hammerstad adjusts resistance only. Roughness-induced delay is omitted.")
    if any(v.get("model") == "modified_hammerstad" for v in [trace, plane, *overrides.values()]):
        warnings.append("Modified Hammerstad scales resistance and reactance equally. Use causal_hammerstad for broadband timing.")
    if kind == "microstrip" and "above_layers" in spec:
        warnings.append("Planar coating model. Gap fill and full-width plies approximate the mask profile.")
    if any(p["tan_delta"] and p["dielectric_model"] == "constant" for p in stack.layers):
        warnings.append("Constant loss tangent with fixed permittivity. Use a dispersive model for broadband timing.")
    if any(p["tan_delta"] and p["dielectric_model"] in ("wideband","debye","tabulated") for p in stack.layers):
        warnings.append("Dispersive capacitance uses fixed field participation from each ply's nominal Dk.")
    if len(f) > 1 and np.max(np.diff(f))*length*max(m["delay_s_per_m"] for m in modes.values()) >= 0.4:
        warnings.append("Frequency step risks phase aliasing. Increase sweep resolution before evaluating delay.")
    if max(h, top, w, g, t) * f[-1] * math.sqrt(max(stack.er)) / _C > 0.1:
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
        "materials": {"layers_bottom_to_top":stack.layers,
                      "trace_roughness":trace, "plane_roughness":plane, "face_roughness":overrides},
        "mesh": {"x_mm": (mesh.x*1e3).tolist(), "y_mm": (mesh.y*1e3).tolist(),
                 "nodes_half_section": mesh.signal.size},
        "warnings": warnings,
    }
