"""Joint electrostatic FEM and multiconductor propagation for parallel pairs."""

import numpy as np
from scipy.linalg import expm
from scipy.sparse.linalg import splu

from . import materials, pair
from .materials import _number
from .pair import _C, _EPS, _MU, _dual_length, _segment


def _section(w, g, spacing, lanes, stack, padding, n, gaps=None, widths=None):
    """Use the pair solver's vertical discretization across the entire bundle."""
    h = stack.h
    half = pair._mesh(w, g, stack, padding*h, n)
    y = half.y
    rows = np.nonzero(half.signal)[0]
    bottom, upper = rows.min(), rows.max()
    strip = np.diff(np.r_[0, _segment(w, h, n)])
    margin = np.diff(np.r_[0, _segment(padding*h, h, n, outer=True)])
    x = list(margin[::-1])
    edges = []
    count = len(gaps)+1 if gaps is not None else 2*lanes
    for i in range(count):
        if i:
            gap = gaps[i-1] if gaps is not None else (g if i % 2 else spacing)
            dx = np.diff(np.r_[0, _segment(gap/2, h, n)])
            x.extend(dx)
            x.extend(dx[::-1])
        left = len(x)
        x.extend(strip if widths is None else np.diff(np.r_[0, _segment(widths[i], h, n)]))
        edges.append((left, len(x)))
    x.extend(margin)
    x = np.cumsum(np.r_[0, x])
    x -= x[-1]/2
    nx, ny = len(x), len(y)
    if nx*ny > 250_000 or nx*ny*count > 16_000_000:
        raise ValueError("Bundle mesh too large. Reduce cells_per_height or check dimensions.")
    if np.diff(x).min() < h*1e-10:
        raise ValueError("Degenerate horizontal mesh")
    ids = np.full((ny, nx), -1, dtype=int)
    faces = {key: np.zeros_like(ids, dtype=float) for key in
             ("trace_bottom", "trace_top", "trace_sides", "plane_lower")}
    for i, (left, right) in enumerate(edges):
        ix, iy = slice(left, right+1), slice(bottom, upper+1)
        ids[iy, ix] = i
        faces["trace_bottom"][bottom, ix] = _dual_length(x[ix])
        faces["trace_top"][upper, ix] = _dual_length(x[ix])
        for j in (left, right):
            faces["trace_sides"][iy, j] = _dual_length(y[iy])
    faces["plane_lower"][0] = _dual_length(x)
    if stack.top:
        faces["plane_upper"] = np.zeros_like(ids, dtype=float)
        faces["plane_upper"][-1] = _dual_length(x)

    # Integrated bilinear shape-function gradients, counterclockwise from lower left.
    ll = np.arange(nx*ny, dtype=np.int32).reshape(ny, nx)[:-1, :-1].ravel()
    cells = ll[:, None] + np.array([0, 1, nx+1, nx], dtype=np.int32)
    kx = np.array([[2,-2,-1,1], [-2,2,1,-1], [-1,1,2,-2], [1,-1,-2,2]])
    ky = np.array([[2,1,-1,-2], [1,2,-2,-1], [-1,-2,2,1], [-2,-1,1,2]])
    ratio = (np.diff(y)[:, None] / np.diff(x)[None, :]).reshape(-1, 1, 1)
    stiffness = (kx*ratio + ky/ratio) / 6
    indices = np.repeat(half.layer_indices[::len(half.x)-1], nx-1)
    ground = np.broadcast_to(half.ground[:, :1], ids.shape)
    mesh = pair._Mesh(x, y, ids >= 0, ground, None, None, cells, stiffness, indices)
    return mesh, ids.ravel(), faces


def _field(mesh, ids, er, surface=None, batch=8):
    """Factor once. Retain only the surface charges needed by the loss model."""
    matrix = mesh.assemble(er)
    free = (ids < 0) & ~mesh.ground.ravel()
    lu = splu(matrix[free][:, free].tocsc())
    count = int(ids.max()+1)
    phi = np.empty((len(ids),count))
    if surface is not None:
        charge = np.empty((surface.sum(),count))
        cap = np.zeros((count,count))
        signal = ids>=0
    for start in range(0,count,batch):
        sl = slice(start,min(start+batch,count))
        block = (ids[:,None]==np.arange(sl.start,sl.stop)).astype(float)
        block[free] = lu.solve(-(matrix @ block)[free])
        phi[:,sl] = block
        if surface is not None:
            q = _EPS * (matrix @ block)
            charge[:,sl] = q[surface]
            np.add.at(cap[:,sl],ids[signal],q[signal])
    if surface is None:
        return phi, None, None
    return phi, charge, (cap + cap.T)/2


def _extract(mesh, ids, faces, stack):
    ds = sum(faces.values()).ravel()
    surface = ds > 0
    phi, charge, vacuum = _field(mesh, ids, np.ones_like(stack.er),surface)
    inv = np.linalg.inv(vacuum)
    # Unit current excitations in vacuum give normalized longitudinal sheet currents.
    density = (charge @ inv)/ds[surface, None]
    factors = {key: density.T @ (density*value.ravel()[surface, None])
               for key, value in faces.items()}
    del charge, density
    if np.ptp(stack.er):
        del phi
        phi, _, _ = _field(mesh, ids, stack.er)
    # Integrate the cross terms for all excitations to preserve mutual losses.
    layers = np.zeros((len(stack.er), len(inv), len(inv)))
    for i in range(0, len(mesh.cells), 4096):
        sl = slice(i, i+4096)
        v = phi[mesh.cells[sl]]
        v -= v[:, :1].copy()
        kv = mesh.stiffness[sl] @ v
        indices = mesh.layer_indices[sl]
        for j in np.unique(indices):
            mask = indices == j
            layers[j] += v[mask].reshape(-1, len(inv)).T @ kv[mask].reshape(-1, len(inv))
    layers = (layers + layers.transpose(0, 2, 1)) * (_EPS*stack.er[:, None, None]/2)
    return vacuum, inv/_C**2, layers, factors


def _wave(z, y, length, z0):
    """Symmetric line. Convert a short transfer matrix to waves and double in S."""
    n = len(z)
    eye = np.eye(n)
    a, b = z*(length/z0), y*(length*z0)
    scale = max(np.linalg.norm(a, np.inf), np.linalg.norm(b, np.inf))
    steps = max(0, int(np.ceil(np.log2(max(1, scale/8)))))
    # Forward/backward power wave basis, currents positive toward the far end.
    m = np.block([[a+b, b-a], [a-b, -a-b]]) / (2**(steps+1))
    transfer = expm(m)
    t = np.linalg.solve(transfer[:n, :n], eye)
    r = transfer[n:, :n] @ t
    for _ in range(steps):
        internal = np.linalg.solve(eye - r@r, t)
        r, t = r + t@r@internal, t@internal
    return np.block([[r, t], [t, r]])


def _nominal(inductance, cap, diff=None):
    # SPD characteristic impedance satisfies Zc C Zc = L.
    root = np.linalg.cholesky(cap)
    values, vectors = np.linalg.eigh(root.T @ inductance @ root)
    transform = np.linalg.solve(root.T, vectors)
    zc = (transform * np.sqrt(values)) @ transform.T
    if diff is None:
        diff = np.eye(len(cap))[::2] - np.eye(len(cap))[1::2]
    return np.diag(diff @ zc @ diff.T), np.sqrt(values[-1]), zc


def solve(spec, *, groups=None, widths_mm=None, gaps_mm=None, per_length=False):
    """Compute single-ended S parameters, near lanes first then far lanes."""
    if not isinstance(spec, dict):
        raise ValueError("Expected a bundle specification object")
    if groups is None:
        lanes = pair._count(spec, "lanes", None, 1, 1024)
        groups = [[f"{i}+",f"{i}-"] for i in range(1,lanes+1)]
    else:
        lanes = len(groups)
    names = [net for group in groups for net in group]
    count = len(names)
    n = pair._count(spec, "cells_per_height", 8, 4, 128)
    padding = _number(spec, "padding_heights", 10, minimum=2, maximum=100)
    w, g, spacing, length = [_number(spec, key, minimum=1e-6, maximum=1e6)*1e-3
                             for key in ("width_mm", "gap_mm", "pair_gap_mm", "length_mm")]
    t = _number(spec, "thickness_mm", maximum=1e6)*1e-3
    rho = _number(spec, "rho_ohm_m", 1.724e-8, maximum=1)
    if rho and not t:
        raise ValueError("A zero-thickness trace requires rho_ohm_m=0")
    z0 = _number(spec, "z0_ohm", 50, minimum=1e-6, maximum=1e6)
    f = pair._frequencies(spec)
    if len(f)*(2*count)**2 > 5_000_000:
        raise ValueError("Reduce the number of frequency samples or lanes")
    stack = materials.stack(spec, t, f, padding)
    gaps = []
    diff = []
    offset = 0
    for group in groups:
        if offset:
            gaps.append(spacing)
        if len(group)==2:
            gaps.append(g)
            row = np.zeros(count)
            row[offset:offset+2] = [1,-1]
            diff.append(row)
        offset += len(group)
    widths=None
    if widths_mm is not None or gaps_mm is not None:
        widths=np.asarray(widths_mm,dtype=float)*1e-3
        gaps=np.asarray(gaps_mm,dtype=float)*1e-3
        if (widths.shape!=(count,) or gaps.shape!=(count-1,) or
                any(not np.isfinite(a).all() or np.any(a<1e-9) or np.any(a>1000)
                    for a in (widths,gaps))):
            raise ValueError("Provide one positive width per trace and one gap per neighbor")
    mesh, ids, faces = _section(w, g, spacing, lanes, stack, padding, n, gaps, widths)
    trace = spec.get("trace_roughness", {"model":"smooth"})
    plane = spec.get("plane_roughness", {"model":"smooth"})
    overrides = spec.get("face_roughness", {})
    if not isinstance(overrides, dict) or overrides.keys()-faces.keys() or (overrides and not rho):
        raise ValueError("Check face_roughness names and conductor resistivity")
    rs = np.sqrt(np.pi*f*_MU*rho)
    face_z = {}
    for name in faces:
        if name.startswith("trace"):
            face_z[name] = rs*materials.roughness(overrides.get(name, trace), f, rho)
        else:
            face_z[name] = materials.surface_impedance(overrides.get(name, plane), f, rho)
    vacuum, inductance, layers, factors = _extract(mesh, ids, faces, stack)
    cap = layers.sum(axis=0)
    impedance, delay, zc = _nominal(inductance, cap, np.asarray(diff).reshape(-1,count))
    loss=sum(v for k, v in factors.items() if k.startswith("trace"))
    # Normalize the surface operator by the individual DC resistances.
    # Congruence preserves symmetry and the DC and skin-effect limits.
    if rho and widths is not None:
        dc=np.sqrt(rho/(widths*t))
        loss=loss/np.outer(dc,dc)
    eigen, vectors = np.linalg.eigh(loss)
    if per_length:
        series,shunt=[],[]
    s = np.empty((len(f), 2*count, 2*count), complex)
    for i, omega in enumerate(2*np.pi*f):
        z = 1j*omega*inductance
        if rho:
            if widths is None:
                smooth = np.sqrt((rho/(w*t))**2 + 2j*(rs[i]*eigen)**2)
                z += (vectors*smooth) @ vectors.T
            else:
                smooth=np.sqrt(1+2j*(rs[i]*eigen)**2)
                z += ((vectors*smooth) @ vectors.T)*np.outer(dc,dc)
            for name, factor in factors.items():
                z += face_z[name][i]*factor
        y = 1j*omega*sum(eps[i]*c for eps, c in zip(stack.relative_eps, layers))
        if per_length:
            series.append(z)
            shunt.append(y)
        else:
            s[i] = _wave(z, y, length, z0)
    if per_length:
        if not np.isfinite([series,shunt]).all():
            raise ValueError("Invalid series or shunt matrices")
        return np.asarray(series),np.asarray(shunt)
    if not np.isfinite(s).all():
        raise ValueError("Nonfinite bundle response. Check geometry and material inputs.")
    warnings = [
        "Uniform parallel quasi-TEM section only. Excludes launches, vias, connector and radiation.",
        "Mesh convergence unverified. Refine cells_per_height and vary padding_heights before comparison.",
    ]
    if rho:
        warnings.append("Vacuum-weighted conductor loss with ideal DC returns. Skin transition is approximate.")
    if any(v.get("model") in ("gradient","groiss") for v in [trace,plane,*overrides.values()]):
        warnings.append("Thick foil boundary approximation. Check gradient resolution and use Groiss for frequency-domain screening only.")
    if any(x.get("model") == "hammerstad" for x in [trace, plane, *overrides.values()]):
        warnings.append("Hammerstad roughness excludes excess phase delay.")
    if any(v.get("model") == "modified_hammerstad" for v in [trace, plane, *overrides.values()]):
        warnings.append("Modified Hammerstad scales resistance and reactance equally. Use causal_hammerstad for broadband timing.")
    if any(p["tan_delta"] and p["dielectric_model"] == "constant" for p in stack.layers):
        warnings.append("Fixed loss tangent and Dk may bias broadband timing.")
    if any(p["dielectric_model"] != "constant" for p in stack.layers):
        warnings.append("Dispersive plies use fields fixed at nominal Dk.")
    if len(f) > 1 and np.max(np.diff(f))*length*delay >= .4:
        warnings.append("Frequency step risks phase aliasing. Refine before evaluating delay.")
    if max(stack.h, stack.top, w, g, t, spacing if lanes > 1 else 0)*f[-1]*np.sqrt(max(stack.er))/_C > .1:
        warnings.append("Local transverse dimension exceeds one tenth of a dielectric wavelength. Check full wave.")
    return dict(frequency_hz=f.tolist(), s_real=s.real.tolist(), s_imag=s.imag.tolist(),
                z0_ohm=z0, lanes=lanes, impedance_diff_ohm=impedance.tolist(),
                port_order=[end+net for end in ("near","far") for net in names],
                characteristic_impedance_ohm=zc.tolist(),
                c_f_per_m=cap.tolist(), c_vacuum_f_per_m=vacuum.tolist(),
                l_external_h_per_m=inductance.tolist(),
                materials=dict(layers_bottom_to_top=stack.layers, trace_roughness=trace,
                               plane_roughness=plane, face_roughness=overrides),
                mesh=dict(nodes=ids.size, x_mm=(mesh.x*1e3).tolist(), y_mm=(mesh.y*1e3).tolist()),
                warnings=warnings)
