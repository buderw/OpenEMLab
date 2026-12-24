"""Partition a common routed bank at user planes or around clustered drills."""
import math

import shapely as sh

from .board import Board, GRID, _positive


_LINE = {"cells_per_height", "padding_heights", "rho_ohm_m", "include_fields",
         "trace_roughness", "plane_roughness", "face_roughness", "gap_material"}
_WINDOW = {"via_models", "backend", "bisect_mesh", "anchor_grid", "large_mesh", "max_free_edges", "via_refine", "volume_mesher", "mesh_mm", "air_mm", "curve_tolerance_mm", "edge_refinement_mm", "port_strip_mm", "local_port_mesh", "port_audit", "refine",
           "cells_per_ply", "air_cells", "max_dielectric_step_mm", "max_tetrahedra", "ply_grading", "port_mode", "port_refinements", "near_layers", "far_layers",
           "conductor", "plating_mm", "barrel_roughness", "rho_ohm_m", "trace_roughness",
           "plane_roughness", "face_roughness", "adaptive_sweep", "sidewalls",
           "frequency_workers", "finite_foil", "foil_fill", "factorization",
           "reduce_to_reference_planes","clamp_reference_vias"}


def _coords(values, n):
    if (not isinstance(values, list) or len(values) != n or
            any(type(v) not in (int, float) or not math.isfinite(v) for v in values)):
        raise ValueError(f"Expected {n} finite hybrid coordinates in mm.")
    return values


def _options(item, key, allowed):
    options = item.get(key, {})
    if not isinstance(options, dict):
        raise ValueError(f"Hybrid {key} settings must be an object.")
    unknown = set(options) - allowed
    if unknown:
        raise ValueError(f"Unsupported hybrid {key} settings {sorted(unknown)}. "
                         "Sections must share their board, planes and materials.")
    return options


def _join(section, end, line, metal):
    """Compare a window face to the adjoining extracted line cross section."""
    meta = line["route_metadata"]
    layer, refs = meta["layer"], meta["reference_layers"]
    key = end + "_layers"
    layers = section.setdefault(key, [layer, *refs])
    if (not isinstance(layers, list) or len(layers) != 1 + len(refs) or
            layers[0] != layer or any(ref not in layers[1:] for ref in refs)):
        raise ValueError(f"{key} must match adjoining line layers {[layer, *refs]}.")
    mode = section.get("port_mode", "auto")
    if mode not in ("auto", "quasi_tem", "wave", "single" if len(refs) == 1 else "split"):
        raise ValueError(f"Incompatible port_mode for {end} return layers.")
    x0, y0, x1, y1 = section["bounds_mm"]
    x = x0 if end == "near" else x1
    edge = sh.LineString([(x, y0), (x, y1)])
    names = [n for pair in section["nets"] for n in pair]
    ports = meta["ports_xy_mm"]
    points = ports[len(names):] if end == "near" else ports[:len(names)]
    half = line["width_mm"] / 2
    for net, (px, y) in zip(names, points):
        strip = edge.intersection(metal.get((net, layer), sh.Polygon()))
        if (strip.geom_type != "LineString" or not strip.length or abs(px-x) > GRID or
                abs(strip.bounds[1] - (y-half)) > GRID or abs(strip.bounds[3] - (y+half)) > GRID):
            raise ValueError(f"Hybrid {end} strip mismatch on {net} at x={x:g} mm.")
    expected = _expected_keys(section, layer, refs)
    for (net, foil), shape in metal.items():
        if (net==section["reference_net"] and foil!=layer and shape.covers(edge)
                and all(metal.get((net,r),sh.Polygon()).covers(edge) for r in refs)):
            continue
        if (net, foil) not in expected and shape.intersects(edge):
            raise ValueError(f"Extra copper at {end} join on {net} {foil}.")
    ys = [y for _, y in points]
    for ref, height in zip(refs, [line["height_mm"], line.get("top_height_mm")]):
        margin = half + 3 * height
        span = sh.LineString([(x, min(ys)-margin), (x, max(ys)+margin)])
        if not metal.get((section["reference_net"], ref), sh.Polygon()).covers(span):
            raise ValueError(f"Hybrid {end} reference coverage on {ref} needs three heights of clearance.")


def _expected_keys(section, layer, refs):
    return ({(net, layer) for pair in section["nets"] for net in pair} |
            {(section["reference_net"], ref) for ref in refs})


def _check_paths(section, metal, holes, signals):
    """Follow joined polygon islands and plated lands inside this window only."""
    x0, y0, x1, y1 = section["bounds_mm"]
    edges = [sh.LineString([(x, y0), (x, y1)]) for x in (x0, x1)]
    for net in [*sorted(signals), section["reference_net"]]:
        islands = [(layer, part) for (n, layer), shape in metal.items() if n == net
                   for part in sh.get_parts(shape) if part.area]
        groups = list(range(len(islands)))
        for via, bore in holes:
            if via.net != net:
                continue
            touching = {groups[i] for i, (layer, part) in enumerate(islands)
                        if layer in via.land_layers and sh.dwithin(part, bore, GRID)}
            if touching:
                root = min(touching)
                groups = [root if g in touching else g for g in groups]
        ends = []
        for end, edge in zip(("near", "far"), edges):
            layers = section[end + "_layers"]
            active = layers[:1] if net in signals else layers[1:]
            ends.append({groups[i] for i, (layer, part) in enumerate(islands)
                         if layer in active and part.intersection(edge).length})
        if not ends[0] or ends[0] != ends[1]:
            raise ValueError(f"Disconnected hybrid path for {net} between {x0:g} and {x1:g} mm.")


def _validate_geometry(board, sections, signals):
    from .cutout import _geometry
    from . import routes, routebank

    lines = [routes.extract(dict(s, nets=s["nets"][0])) if len(s["nets"]) == 1
             else routebank.extract(s) for s in sections[::2]]
    for section, line in zip(sections[::2], lines):
        meta = line["route_metadata"]
        if meta["sha256"] != board.digest:
            raise ValueError("Board changed during hybrid extraction.")
        region = sh.box(*section["line_bounds_mm"])
        expected = _expected_keys(section, meta["layer"], meta["reference_layers"])
        for key, shape in board.copper.items():
            if (key[0]==section["reference_net"] and key[1]!=meta["layer"] and shape.covers(region)
                    and all(board.copper[key[0],r].covers(region) for r in meta["reference_layers"])):
                continue
            if key not in expected and shape.intersects(region):
                raise ValueError(f"Excluded copper on {key[0]} {key[1]} in hybrid line. Enlarge the window.")
        if any(h.intersects(region) for holes in board.holes.values() for h in holes):
            raise ValueError("Drill in hybrid line. Enlarge the window.")

    for section, left, right in zip(sections[1::2], lines, lines[1:]):
        region = sh.box(*section["bounds_mm"])
        raw = {key: shape.intersection(region) for key, shape in board.copper.items()
               if shape.intersects(region)}
        raw = {key: sh.union_all([p for p in sh.get_parts(shape) if p.area])
               for key, shape in raw.items() if shape.area}
        for end, line in (("near", left), ("far", right)):
            _join(section, end, line, raw)
        # Check the exact polygon simplification used by the full-wave mesher too.
        coupon, metal, holes, _, _ = _geometry(dict(section, nets=sorted(signals)))
        if coupon.digest != board.digest:
            raise ValueError("Board changed during hybrid extraction.")
        for end, line in (("near", left), ("far", right)):
            _join(section, end, line, metal)
        _check_paths(section, raw, [(via, via.bore) for via, _ in holes], signals)
        _check_paths(section, metal, holes, signals)


def _features(board, signals, area, margin):
    """Project non-horizontal signal edges and all drill footprints onto X."""
    spans = []
    x0, _, x1, _ = area.bounds
    for (net, _), shape in board.copper.items():
        if net not in signals:
            continue
        for part in sh.get_parts(shape.intersection(area)):
            if not part.area:
                continue
            for ring in [part.exterior, *part.interiors]:
                points = list(ring.coords)
                for (x,y), (u,v) in zip(points, points[1:]):
                    if y == v or (x == u and x in (x0, x1)):
                        continue
                    spans.append((min(x,u),max(x,u)))
    for holes in board.holes.values():
        for hole in holes:
            if hole.intersects(area):
                spans.append((hole.bounds[0], hole.bounds[2]))
    merged = []
    for a,b in sorted(spans):
        left,right = round(a-margin, 6), round(b+margin, 6)
        if merged and left <= merged[-1][1]+GRID:
            merged[-1][1] = max(merged[-1][1], right)
        else:
            merged.append([left,right])
    return merged


def expand(item, *, single=False, lanes=8):
    required = {"board", "nets", "reference_net", "bounds_mm"}
    if not isinstance(item, dict) or required - set(item) or item.get("type", "hybrid") != "hybrid":
        raise ValueError("Hybrid requires board, nets, reference_net and bounds_mm.")
    shared = {"board", "nets", "reference_net", "via_padstacks", "thickness_mm_by_layer",
              "er", "tan_delta", "dielectric_model", "reference_hz", "relaxation_low_hz",
              "relaxation_high_hz"}
    common = {k: item[k] for k in shared if k in item}
    allowed = {"type", "name", "bounds_mm", "windows_mm", "via_margin_mm", "feature_margin_mm", "line", "window"}
    if set(item) - allowed - shared:
        raise ValueError("Unsupported hybrid settings. Put model options in line or window.")
    pairs = [item["nets"]] if single else item["nets"]
    if (not isinstance(pairs, list) or len(pairs) != (1 if single else lanes) or
            any(not isinstance(pair, list) or len(pair) != 2 for pair in pairs)):
        raise ValueError("Expected a single [P,N] pair." if single else f"Hybrid requires {lanes} ordered pairs.")
    names = [n for pair in pairs for n in pair]
    ref = item["reference_net"]
    if (not all(isinstance(n, str) and n.strip() for n in [*names, ref]) or
            len(set([*names, ref])) != len(names)+1):
        raise ValueError("Hybrid requires distinct signals and reference.")
    common["nets"] = pairs
    signals = set(names)
    line = _options(item, "line", _LINE)
    window = _options(item, "window", _WINDOW)
    for key in ("mesh_mm", "air_mm"):
        _positive(window.get(key), key)
    x0, y0, x1, y1 = _coords(item["bounds_mm"], 4)
    if x1 <= x0 or y1 <= y0:
        raise ValueError("Expected finite increasing hybrid bounds.")
    if len(set(item) & {"windows_mm", "via_margin_mm", "feature_margin_mm"}) != 1:
        raise ValueError("Choose automatic via margins or explicit windows or feature_margin_mm.")

    board = Board(common)
    inventory = board.inventory()
    if inventory["unmodeled"]:
        raise ValueError(f"Unmodeled coupon features {inventory['unmodeled']}")
    board.build(set(inventory["named_nets"]) | signals | {ref})
    area = sh.box(x0, y0, x1, y1)
    vias = [v for v in board.barrels if v.net in signals and v.bore.intersects(area)]
    if "windows_mm" in item:
        spans = item["windows_mm"]
    elif "feature_margin_mm" in item:
        margin = _positive(item["feature_margin_mm"], "feature_margin_mm")
        spans = _features(board, signals, area, margin)
    else:
        margin = _positive(item["via_margin_mm"], "via_margin_mm")
        spans = []
        for x in sorted(v.center[0] for v in vias):
            if spans and x-margin <= spans[-1][1]:
                spans[-1][1] = x+margin
            else:
                spans.append([x-margin, x+margin])
    if not isinstance(spans, list) or not spans:
        raise ValueError("No hybrid transitions. Use a kicad section for uniform traces.")
    sections = []
    name = item.get("name", "PCB")

    def uniform(left, right):
        sections.append(dict(**common, **line, type="kicad", name=f"{name} line at {left:g} mm",
                             line_bounds_mm=[left, y0, right, y1]))

    start = x0
    for span in spans:
        left, right = _coords(span, 2)
        if not start < left < right < x1:
            raise ValueError("Hybrid windows must be ordered, disjoint and strictly inside the routed span.")
        uniform(start, left)
        sections.append(dict(**common, **window, type="cutout", name=f"{name} window at {left:g} mm",
                             bounds_mm=[left, y0, right, y1]))
        start = right
    uniform(start, x1)
    for via in vias:
        if not any(sh.contains_properly(sh.box(*s["bounds_mm"]), via.bore) for s in sections[1::2]):
            raise ValueError("Hybrid window misses a signal drill.")
    sides = sh.MultiLineString([[(x0, y), (x1, y)] for y in (y0, y1)])
    for (net, layer), shape in board.copper.items():
        if net != ref and shape.intersects(sides):
            raise ValueError(f"Hybrid side boundary clips {net} on {layer}. Widen bounds_mm.")
    _validate_geometry(board, sections, signals)
    if single:
        for section in sections:
            section["nets"] = pairs[0]
    return sections
