"""Trim only exterior regions isolated by continuous PEC reference sheets."""
from copy import copy

import shapely as sh


def reduce(board, metal, holes, spec):
    """Return a cutout-only board view, clipped geometry and an optional audit."""
    enabled = spec.get("reduce_to_reference_planes", False)
    if type(enabled) is not bool:
        raise ValueError("reduce_to_reference_planes must be a boolean")
    if not enabled:
        return board, metal, holes, None

    layers = board.layers
    signals = set(spec["nets"])
    if signals.difference(net for net, _ in metal):
        raise ValueError("Missing signal copper inside the cutout")
    active = [layers.index(layer) for net, layer in metal if net in signals]
    box = sh.box(*map(float, spec["bounds_mm"]))
    drilled = {layer for via, _ in holes for layer in via.layers}

    def barrier(indices):
        for i in indices:
            layer = layers[i]
            key = spec["reference_net"], layer
            # Require full coverage both before and after curve simplification.
            # A plated reference bore is still an aperture through the sheet.
            if (layer not in drilled and key in metal and
                    board.copper[key].covers(box) and metal[key].covers(box)):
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
    barrels = [(via, bore) for via, bore in holes if via.layers[0] in retained]
    return view, sheets, barrels, audit
