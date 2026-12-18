"""Exposed surface quadrature for the finite-foil cutout perturbation."""
import numpy as np

from .materials import surface_impedance


def foil_surfaces(spec, groups, mesh, f, rho):
    """Return field-side tetrahedra, unit normals, areas in m² and impedances."""
    overrides = spec.get("face_roughness", {})
    allowed = {kind + "_" + side for kind in ("plane", "trace")
               for side in ("top", "bottom", "edge")}
    if not isinstance(overrides, dict) or set(overrides) - allowed:
        raise ValueError("Finite foil face_roughness accepts " + ", ".join(sorted(allowed)))

    # Visit each internal facet in both directions, retaining only the side
    # whose field is defined. Domain cuts through foil have no exposed surface.
    material = groups["foil_cells"]
    internal = np.flatnonzero(mesh.f2t[1] >= 0)
    facets = np.tile(internal, 2)
    field = mesh.f2t[:, internal].ravel()
    other = mesh.f2t[::-1, internal].ravel()
    barrel = np.zeros(mesh.nfacets, bool)
    barrel[groups["barrel"]] = True
    exposed = (material[field] == 0) & ((material[other] != 0) | barrel[facets])
    field, other, facets = field[exposed], other[exposed], facets[exposed]

    a, b, c = mesh.p.T[mesh.facets[:, facets]]
    normal = np.cross(b - a, c - a)
    twice_area = np.linalg.norm(normal, axis=1)
    normal /= twice_area[:, None]
    toward_field = mesh.p[:, mesh.t[:, field]].mean(axis=1).T - a
    normal[np.sum(normal * toward_field, axis=1) < 0] *= -1
    area = twice_area / 2
    smooth = surface_impedance({"model": "smooth"}, f, rho)
    surfaces = {}

    def add(key, mask, default):
        impedance = surface_impedance(overrides[key], f, rho) if key in overrides else default
        if mask.any():
            surfaces[key] = (field[mask], normal[mask], area[mask], impedance)

    # The bore has priority at foil contacts. Between lands its two field
    # sides both contribute, as in the thin-sheet barrel model.
    bore = barrel[facets]
    if bore.any():
        add("barrel", bore, surface_impedance(spec.get("barrel_roughness", {"model": "smooth"}), f, rho))
    for code, kind in enumerate(("plane", "trace"), start=1):
        mask = (material[other] == code) & ~bore
        default = surface_impedance(spec.get(kind + "_roughness", {"model": "smooth"}), f, rho)
        # Extrusion makes every facet horizontal or vertical. KiCad depth
        # increases from F.Cu toward B.Cu.
        add(kind + "_top", mask & (normal[:, 2] < -.5), default)
        add(kind + "_bottom", mask & (normal[:, 2] > .5), default)
        add(kind + "_edge", mask & (abs(normal[:, 2]) <= .5), default)
    return surfaces, smooth
