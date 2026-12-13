"""Linear-triangle DC sheet conduction with explicit return paths and plated vias."""
from __future__ import annotations

from math import isfinite, pi
from numbers import Integral
from warnings import catch_warnings, simplefilter

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import MatrixRankWarning, spsolve


def _positive(x, field):
    if isinstance(x, bool) or not isinstance(x, (float, int, np.number)) or not isfinite(x) or x <= 0:
        raise ValueError(f"{field} must be finite and positive")
    return float(x)


def _integer(x, field):
    if isinstance(x, bool) or not isinstance(x, Integral) or x < 1:
        raise ValueError(f"{field} must be a positive integer")
    return int(x)


def _name(x, field):
    if not isinstance(x, str) or not x.strip():
        raise ValueError(f"{field} must be a nonempty name")
    return x


def loop_spec(data):
    """Expand the two-strip benchmark into a general model. Reads inputs only."""
    if data.get("strips", 2) != 2 or data.get("contact", "full end faces, zero resistance") != "full end faces, zero resistance":
        raise ValueError("The loop shorthand is for two strips with ideal full end contacts")
    return {
        "rho_ohm_m": data["rho_ohm_m"],
        "fields": data.get("fields", False),
        "sheets": [
            {"name": name, "size_m": [data["length_m"], data["width_m"]],
             "cells": data.get("cells", [50, 4]), "thickness_m": data["thickness_m"],
             "contacts": {"left": left, "right": right}}
            for name, left, right in [("power", "vin", "vdd"), ("return", "gnd", "vss")]
        ],
        "source": {"positive": "vin", "negative": "gnd", "voltage_V": data["supply_V"]},
        "loads": [{"name": "load", "positive": "vdd", "negative": "vss", "current_A": data["load_A"]}],
    }


def _via(via, rho):
    dims = {"length_m", "finished_hole_m", "plating_m"}
    if "resistance_ohm" in via:
        if dims.intersection(via):
            raise ValueError("Specify via resistance or barrel dimensions, not both")
        r = _positive(via["resistance_ohm"], "resistance_ohm")
    else:
        length, diameter, plating = (_positive(via[k], k) for k in ("length_m", "finished_hole_m", "plating_m"))
        # pi * [(D/2 + plating)^2 - (D/2)^2]
        r = rho * length / (pi * plating * (diameter + plating))
    return (via["from"], via["to"], r, via["name"])


def solve(spec: dict) -> dict:
    """Solve the strip shorthand, a set of rectangular sheets, or an explicit mesh."""
    if "input" in spec and spec.get("case") == "dc_loop":
        spec = {**spec["input"], "fields": spec.get("fields", spec["input"].get("fields", False))}
    if "length_m" in spec:
        spec = loop_spec(spec)
    rho = _positive(spec["rho_ohm_m"], "rho_ohm_m")
    vias = [_via(v, rho) for v in spec.get("vias", [])]
    if "nodes" in spec:
        if "sheets" in spec:
            raise ValueError("Provide either sheets or an explicit mesh")
        return solve_mesh(spec["nodes"], spec["triangles"], vias, spec["terminals"], spec)
    nodes, triangles, terminals, sheets = [], [], {}, {}
    for sheet in spec["sheets"]:
        name = _name(sheet["name"], "sheet name")
        if name in sheets:
            raise ValueError(f"Duplicate sheet {name}")
        w, h = (_positive(x, "size_m") for x in sheet["size_m"])
        nx, ny = (_integer(x, "cells") for x in sheet["cells"])
        t = _positive(sheet["thickness_m"], "thickness_m")
        x, y = sheet.get("origin_m", [0.0, 0.0])
        offset = len(nodes)
        if (nx + 1) * (ny + 1) + offset > 100_000:
            raise ValueError("Rectangular mesh exceeds 100000 nodes. Reduce cells.")
        grid = np.arange(offset, offset + (nx + 1) * (ny + 1)).reshape(ny + 1, nx + 1)
        xx, yy = np.meshgrid(np.linspace(x, x + w, nx + 1), np.linspace(y, y + h, ny + 1))
        nodes.extend(zip(xx.flat, yy.flat))
        sheets[name] = {"first_node": offset, "node_count": grid.size,
                        "first_triangle": len(triangles), "triangle_count": nx * ny * 2}
        for i in grid[:-1, :-1].flat:
            triangles.extend([(i, i+1, i+nx+2, t), (i, i+nx+2, i+nx+1, t)])
        edges = {"left": grid[:, 0], "right": grid[:, -1], "bottom": grid[0], "top": grid[-1]}
        for edge, terminal in sheet["contacts"].items():
            if edge not in edges:
                raise ValueError(f"Unknown edge {edge} of {name}")
            terminals.setdefault(terminal, []).extend(edges[edge])
    result = solve_mesh(nodes, triangles, vias, terminals, spec)
    result["mesh"]["sheets"] = sheets
    return result


def _elements(nodes, triangles):
    xy = np.asarray(nodes, dtype=float)
    tr = np.asarray(triangles, dtype=float)
    if xy.ndim != 2 or xy.shape[1] != 2 or not len(xy) or not np.isfinite(xy).all():
        raise ValueError("nodes must contain finite (x_m, y_m) coordinates")
    if tr.ndim != 2 or tr.shape[1] != 4 or not len(tr) or not np.isfinite(tr).all():
        raise ValueError("triangles must contain (i, j, k, thickness_m)")
    if np.any(tr[:, 3] <= 0):
        raise ValueError("Triangle thickness must be positive")
    idx = tr[:, :3]
    if np.any(idx < 0) or np.any(idx >= len(xy)) or np.any(idx != np.floor(idx)):
        raise ValueError("Invalid triangle node index")
    idx = idx.astype(np.int64)
    if not np.bincount(idx.ravel(), minlength=len(xy)).all():
        raise ValueError("Mesh contains orphan nodes")
    a, b, c = xy[idx].transpose(1, 0, 2)
    u, v = b - a, c - a
    det = u[:, 0] * v[:, 1] - u[:, 1] * v[:, 0]
    area = np.abs(det) / 2
    if np.any(area == 0):
        raise ValueError("Degenerate triangle")
    # Each row is the in-plane gradient of one linear nodal basis function.
    opposite = np.stack([b - c, v, -u], axis=1)
    grad = np.stack([opposite[:, :, 1], -opposite[:, :, 0]], axis=2) / det[:, None, None]
    return xy, idx, tr[:, 3], area, grad


def _reduce_contacts(terminals, n):
    """Identify equipotential nodes. No connection by coordinate or net name."""
    mapping = np.arange(n)
    taken = np.zeros(n, dtype=bool)
    ids = {}
    for name, group in terminals.items():
        _name(name, "terminal")
        group = list(group)
        if not group or any(not isinstance(i, Integral) or i < 0 or i >= n for i in group):
            raise ValueError(f"Empty or invalid terminal {name}")
        if taken[group].any():
            raise ValueError(f"Overlapping terminal {name}")
        taken[group] = True
        mapping[group] = group[0]
        ids[name] = group[0]
    _, dofs = np.unique(mapping, return_inverse=True)
    return dofs, {k: int(dofs[v]) for k, v in ids.items()}


def _assemble(idx, grad, volume, rho, dofs, ids, contacts, vias):
    # Integral of (thickness/rho) grad(phi_i) dot grad(phi_j) dA.
    k = np.einsum("tik,tjk,t->tij", grad, grad, volume/rho)
    reduced = dofs[idx]
    row = np.repeat(reduced, 3, axis=1).ravel()
    col = np.tile(reduced, (1, 3)).ravel()
    data = k.ravel()
    count = int(dofs.max()) + 1
    branches = []

    def endpoint(item):
        if isinstance(item, str) and item in ids:
            return ids[item]
        if isinstance(item, Integral) and 0 <= item < len(dofs):
            return int(dofs[item])
        raise ValueError(f"Unknown via endpoint {item}")

    seen = set()
    for i, via in enumerate(vias):
        if len(via) not in (3, 4):
            raise ValueError("Via requires two endpoints, resistance and optional name")
        p, n = endpoint(via[0]), endpoint(via[1])
        name = _name(via[3], "via") if len(via) == 4 else f"via{i+1}"
        if name in seen or p == n:
            raise ValueError(f"Duplicate or shorted via {name}")
        branches.append(("vias", name, p, n, _positive(via[2], "via resistance")))
        seen.add(name)
    for name, r in contacts.items():
        if name not in ids:
            raise ValueError(f"Unknown contact {name}")
        branches.append(("contacts", name, count, ids[name], _positive(r, "contact resistance")))
        ids[name] = count
        count += 1
    if branches:
        a, b, g = np.array([(p, n, 1/r) for _, _, p, n, r in branches]).T
        row = np.concatenate((row, a, b, a, b)).astype(int)
        col = np.concatenate((col, a, b, b, a)).astype(int)
        data = np.concatenate((data, g, g, -g, -g))
    mat = coo_matrix((data, (row, col)), shape=(count, count)).tocsr()
    mat.eliminate_zeros()
    # Enforce the zero-row-sum identity after consolidating tied contact nodes.
    mat.setdiag(0)
    mat.setdiag(-np.asarray(mat.sum(axis=1)).ravel())
    return mat, branches


def _circuit(mat, ids, spec):
    source = spec["source"]
    supply = _positive(source["voltage_V"], "voltage_V")
    n, labels = connected_components(mat, directed=False)

    def pair(entry):
        p, m = entry["positive"], entry["negative"]
        if p not in ids or m not in ids or p == m:
            raise ValueError(f"Invalid terminal pair {p}, {m}")
        return ids[p], ids[m]

    plus, minus = pair(source)
    if labels[plus] == labels[minus]:
        raise ValueError("DC short between supply and return through copper or vias")
    active = (labels == labels[plus]) | (labels == labels[minus])
    warnings = []
    if n > 2:
        warnings.append(f"Ignored {n-2} unpowered conductor component(s)")
    rhs = np.zeros(len(labels))
    loads = {}
    for item in spec["loads"]:
        name = _name(item["name"], "load")
        if name in loads:
            raise ValueError(f"Duplicate load {name}")
        p, m = pair(item)
        if labels[p] != labels[plus] or labels[m] != labels[minus]:
            raise ValueError(f"Load {name} has an open or reversed power/return path")
        current = _positive(item["current_A"], "current_A")
        rhs[p] -= current
        rhs[m] += current
        loads[name] = (p, m, current)
    if not loads:
        raise ValueError("Provide at least one load")
    fixed = np.array([plus, minus])
    free = active.copy()
    free[fixed] = False
    voltage = np.zeros(len(labels))
    voltage[plus] = supply
    if free.any():
        kff = mat[free][:, free].tocsc()
        with catch_warnings():
            simplefilter("error", MatrixRankWarning)
            try:
                voltage[free] = spsolve(kff, (rhs - mat @ voltage)[free])
            except MatrixRankWarning as exc:
                raise ValueError("Singular conductor mesh") from exc
    if not np.isfinite(voltage).all():
        raise ValueError("Nonfinite DC solution")
    residual = mat @ voltage - rhs
    total = sum(a for _, _, a in loads.values())
    injected = float(residual[plus])
    returned = float(-residual[minus])
    kcl = max(abs(injected-total), abs(returned-total), float(np.abs(residual[free]).max(initial=0))) / total
    return voltage, active, warnings, loads, supply, injected, returned, kcl


def solve_mesh(nodes, triangles, vias, terminals, spec: dict) -> dict:
    """Solve a conforming 2D triangle mesh. See docs/DC.md for units and conventions."""
    rho = _positive(spec["rho_ohm_m"], "rho_ohm_m")
    xy, idx, thickness, area, grad = _elements(nodes, triangles)
    volume = area * thickness
    dofs, ids = _reduce_contacts(terminals, len(xy))
    mat, branches = _assemble(idx, grad, volume, rho, dofs, ids, spec.get("contact_ohm", {}), vias)
    v, active, warnings, loads, supply, injected, returned, kcl = _circuit(mat, ids, spec)
    # Subtract a local potential reference to reduce cancellation on thin triangles.
    potentials = v[dofs[idx]]
    j = -np.einsum("tik,ti->tk", grad, potentials - potentials[:, :1]) / rho
    element_loss = rho * volume * np.einsum("tk,tk->t", j, j)
    sheet_loss = float(element_loss.sum())
    result = {
        "mesh": {"nodes": len(xy), "triangles": len(idx), "active_dofs": int(active.sum())},
        "terminals": {name: float(v[i]) if active[i] else None for name, i in ids.items()},
        "source": {"voltage_V": supply, "current_A": injected, "return_A": returned,
                   "power_W": injected*supply},
        "loads": {}, "vias": {}, "contacts": {}, "warnings": warnings,
        "sheet_loss_W": sheet_loss,
        "peak_element_A_per_m2": float(np.linalg.norm(j, axis=1).max()),
    }
    loss = sheet_loss
    for group, name, p, n, r in branches:
        current = float(v[p] - v[n]) / r
        power = r * current**2
        loss += power
        result[group][name] = {"resistance_ohm": r, "current_A": current if active[p] else None,
                               "loss_W": power if active[p] else None}
    delivered = 0.
    for name, (p, n, current) in loads.items():
        seen = float(v[p] - v[n])
        delivered += current * seen
        if seen <= 0:
            warnings.append(f"{name} sees nonpositive voltage under the assumed fixed current")
        result["loads"][name] = {"current_A": current, "load_V": seen,
                                 "drop_V": supply - seen, "return_rise_V": float(v[n]),
                                 "power_W": current*seen}
        if len(loads) == 1:
            result.update(loop_ohm=(supply-seen)/current, drop_V=supply-seen,
                          load_V=seen, return_rise_V=float(v[n]))
    power_error = abs(injected*supply - delivered - loss) / (supply * sum(a for _, _, a in loads.values()))
    result["loss_W"] = loss
    result["checks"] = {"relative_kcl": kcl, "relative_power": power_error}
    if max(kcl, power_error) > 1e-6:
        warnings.append("Conservation error exceeds 1e-6. Check conditioning before using results.")
    if spec.get("fields", False):
        result["fields"] = {
            "nodes_m": xy.tolist(),
            "node_V": [float(v[i]) if active[i] else None for i in dofs],
            "triangles": idx.tolist(),
            "thickness_m": thickness.tolist(),
            "J_A_per_m2": [vector if on else None for vector, on in zip(j.tolist(), active[dofs[idx[:, 0]]])],
            "element_loss_W": [p if on else None for p, on in zip(element_loss.tolist(), active[dofs[idx[:, 0]]])],
        }
    return result
