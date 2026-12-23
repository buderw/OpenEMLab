"""Trim only exterior regions isolated by continuous PEC reference sheets."""
from copy import copy

import shapely as sh


def reduce(board, metal, holes, spec):
    """Return a cutout-only board view, clipped geometry and an optional audit."""
    enabled = spec.get("reduce_to_reference_planes", False)
    if type(enabled) is not bool:
        raise ValueError("reduce_to_reference_planes must be a boolean")
    clamp=spec.get("clamp_reference_vias",False)
    if type(clamp)!=bool or (clamp and not enabled):
        raise ValueError("clamp_reference_vias requires a boolean and reduce_to_reference_planes=True.")
    if not enabled:
        return board, metal, holes, None

    layers = board.layers
    signals = set(spec["nets"])
    if signals.difference(net for net, _ in metal):
        raise ValueError("Missing signal copper inside the cutout")
    active = [layers.index(layer) for net, layer in metal if net in signals]
    box = sh.box(*map(float, spec["bounds_mm"]))
    def covered(layer):
        key=spec["reference_net"],layer
        if key not in metal:
            return False
        crossings=[(v,b) for v,b in holes if layer in v.layers]
        original=board.copper[key]
        simplified=metal[key]
        if crossings:
            if not clamp or any(v.net!=spec["reference_net"] or v.layers!=layers
                    or v.backdrill or layer not in v.land_layers
                    or v.name in spec.get("open_return_barrels",[]) for v,_ in crossings):
                return False
            # Seal only known plated bores for the coverage test. A slot or
            # antipad extending past the bore must still disqualify the plane.
            original=sh.union_all([original,*(v.bore for v,_ in crossings)],grid_size=1e-6)
            simplified=sh.union_all([simplified,*(b for _,b in crossings)],grid_size=1e-6)
        return original.covers(box) and simplified.covers(box)

    def barrier(indices):
        for i in indices:
            layer = layers[i]
            if covered(layer):
                return layer
        return None

    upper = barrier(range(min(active) - 1, -1, -1))
    lower = barrier(range(max(active) + 1, len(layers)))
    start = layers.index(upper) if upper else 0
    stop = layers.index(lower) + 1 if lower else len(layers)
    retained = layers[start:stop]
    for end in ("near_layers", "far_layers"):
        if any(layer not in retained for layer in spec.get(end, ())):
            raise ValueError(f"{end} must use adjacent layers inside the retained stack")
    audit = dict(original_layers=list(layers), retained_layers=retained,
                 removed_layers=layers[:start] + layers[stop:],
                 upper_plane=upper, lower_plane=lower)
    if not audit["removed_layers"]:
        return board, metal, holes, audit

    # _dielectric looks up consecutive retained layers in the original stack.
    view = copy(board)
    view.layers = retained
    sheets = {key: shape for key, shape in metal.items() if key[1] in retained}
    barrels=[]
    clamped=[]
    for via,bore in holes:
        span=[layer for layer in via.layers if layer in retained]
        if not span:
            continue
        if span!=via.layers:
            via=copy(via)
            via.layers=span
            via.pad_diameters_mm={k:v for k,v in via.pad_diameters_mm.items() if k in span}
            clamped.append(via.name)
        barrels.append((via,bore))
    if clamped:
        audit["clamped_reference_vias"]=clamped
    view.barrels=[v for v,_ in barrels]
    return view, sheets, barrels, audit
