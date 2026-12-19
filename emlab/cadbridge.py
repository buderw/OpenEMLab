"""Flatten a conservative planar CAD subset and audit mask cleanup."""
import json
import math
import struct
from pathlib import Path

from shapely import affinity, union_all
from shapely.geometry import Point, Polygon, mapping

from . import report


def _one(fields, key, default=None):
    values = [v for k, v in fields if k == key]
    if len(values) == 1:
        return values[0]
    if not values and default is not None:
        return default
    raise ValueError(f"Missing or duplicate CAD field {key}")


def _number(value):
    x = float(value)
    if not math.isfinite(x):
        raise ValueError("Expected finite coordinates")
    return x


def _dxf(path, spec):
    lines = path.read_text(encoding="utf-8-sig").splitlines()
    if len(lines) % 2:
        raise ValueError("Incomplete ASCII DXF pair")
    records = []
    for code, value in zip(lines[::2], lines[1::2]):
        k, v = int(code), value.strip()
        if k == 999:
            continue
        if k == 0:
            records.append((v, []))
        elif not records:
            raise ValueError("Expected DXF section")
        else:
            records[-1][1].append((k, v))
    if not records or records[-1][0] != "EOF":
        raise ValueError("Incomplete DXF")
    cells = {None: []}
    section = cell = units = None
    for kind, fields in records:
        get = lambda key, default=None: _one(fields, key, default)
        if kind == "SECTION":
            section = get(2)
            for i, pair in enumerate(fields[:-1]):
                if pair == (9, "$INSUNITS") and fields[i+1][0] == 70:
                    units = int(fields[i+1][1])
            continue
        if kind == "ENDSEC":
            section = None
            continue
        if section not in ("BLOCKS", "ENTITIES"):
            continue
        if any(k in (30, 38, 39, 42, 210, 220) and _number(v) != 0
               or k == 230 and _number(v) != 1 or k == 67 and int(v)
               for k, v in fields):
            raise ValueError("Only planar model space without bulges is supported")
        if kind == "BLOCK":
            cell = get(2)
            if cell in cells or any(_number(get(k, 0)) for k in (10, 20)):
                raise ValueError("Expected unique zero-base blocks")
            cells[cell] = []
            continue
        if kind == "ENDBLK":
            cell = None
            continue
        layer = get(8, "0")
        if kind == "LWPOLYLINE":
            xy = [(k, _number(v)) for k, v in fields if k in (10, 20)]
            n = int(get(90))
            if (not int(get(70, 0)) & 1 or n < 3 or len(xy) != 2*n
                    or [k for k, _ in xy] != [10, 20]*n
                    or any(k in (40, 41, 43) and _number(v) for k, v in fields)):
                raise ValueError("Expected closed zero-width polyline")
            geometry = Polygon([(x, y) for (_, x), (_, y) in zip(xy[::2], xy[1::2])])
        elif kind == "CIRCLE":
            geometry = Point(_number(get(10)), _number(get(20))).buffer(_number(get(40)), quad_segs=64)
        elif kind == "INSERT":
            if any(_number(get(k, 1)) != 1 for k in (41, 42, 43, 70, 71)):
                raise ValueError("Scaled or array inserts unsupported")
            geometry = (get(2), _number(get(10)), _number(get(20)), _number(get(50, 0)))
        else:
            raise ValueError(f"Unsupported DXF entity {kind}")
        cells[cell].append((layer, geometry))
    scale = {1: 25.4, 2: 304.8, 4: 1, 5: 10, 6: 1000, 13: .001}.get(units)
    if units in (None, 0):
        scale = _number(spec.get("mm_per_unit", 0))
    if not scale or scale <= 0:
        raise ValueError("Unsupported DXF units or missing mm_per_unit")
    return cells, None, scale


def _real8(data):
    if len(data) != 8:
        raise ValueError("Invalid GDS real")
    sign = -1 if data[0] & 128 else 1
    return sign * int.from_bytes(data[1:], "big") * 16.0**((data[0] & 127) - 64) / 2**56


def _gds(path, spec):
    data = path.read_bytes()
    pos = 0
    cells, refs = {}, set()
    cell = element = scale = None
    while pos < len(data):
        if len(data)-pos < 4:
            raise ValueError("Truncated GDS header")
        length, key = struct.unpack_from(">HH", data, pos)
        if length < 4 or length % 2 or pos+length > len(data):
            raise ValueError("Invalid GDS length")
        value = data[pos+4:pos+length]
        pos += length
        if key == 0x0400:
            if element or cell or any(data[pos:]):
                raise ValueError("Invalid GDS end")
            break
        if key in (0x0002, 0x0102, 0x0206, 0x0502):
            continue
        if key == 0x0305 and len(value) == 16:
            scale = _real8(value[8:])*1000
        elif key == 0x0606:
            cell = value.rstrip(b"\0").decode("ascii")
            if not cell or cell in cells:
                raise ValueError("Invalid GDS cell")
            cells[cell] = []
        elif key == 0x0700 and not element:
            cell = None
        elif key in (0x0800, 0x0a00) and cell and not element:
            element, fields = key, []
        elif key in (0x0d02, 0x0e02, 0x1003, 0x1206, 0x1a01, 0x1c05) and element:
            fields.append((key, value))
        elif key == 0x1100 and element:
            raw = _one(fields, 0x1003)
            if len(raw) % 8:
                raise ValueError("Incomplete GDS coordinates")
            points = list(struct.iter_unpack(">ii", raw))
            if element == 0x0800:
                if len(points) < 4 or points[0] != points[-1]:
                    raise ValueError("Open GDS boundary")
                layer = "/".join(str(int.from_bytes(_one(fields, k), "big")) for k in (0x0d02, 0x0e02))
                geometry = Polygon(points)
            else:
                name = _one(fields, 0x1206).rstrip(b"\0").decode("ascii")
                if len(points) != 1 or any(_one(fields, 0x1a01, b"")):
                    raise ValueError("Expected unmirrored single GDS reference")
                angle = _real8(_one(fields, 0x1c05, bytes(8)))
                refs.add(name)
                layer, geometry = None, (name, *points[0], angle)
            cells[cell].append((layer, geometry))
            element = None
        else:
            raise ValueError(f"Unsupported GDS record {key:04x}")
    else:
        raise ValueError("Missing GDS end")
    roots = set(cells)-refs
    if not scale or scale <= 0 or ("top" not in spec and len(roots) != 1):
        raise ValueError("Expected GDS units and a unique root or explicit top")
    return cells, spec["top"] if "top" in spec else roots.pop(), scale


def _flatten(cells, top, scale):
    layers = {}
    instances = visited = 0

    def walk(cell, stack, x, y, angle, inherited):
        nonlocal instances, visited
        if cell in stack or len(stack) >= 48 or cell not in cells:
            raise ValueError("Cyclic, deep or missing cell reference")
        for layer, obj in cells[cell]:
            visited += 1
            if visited > 100000:
                raise ValueError("Too many expanded entities")
            if layer == "0":
                layer = inherited
            if isinstance(obj, tuple):
                name, dx, dy, rotation = obj
                a = math.radians(angle)
                instances += 1
                walk(name, stack+(cell,), x+dx*math.cos(a)-dy*math.sin(a),
                     y+dx*math.sin(a)+dy*math.cos(a), angle+rotation, layer)
            else:
                poly = affinity.translate(affinity.rotate(obj, angle, origin=(0, 0)), x, y)
                poly = affinity.scale(poly, scale, scale, origin=(0, 0))
                if not poly.is_valid or poly.is_empty or not math.isfinite(poly.area):
                    raise ValueError("Invalid CAD polygon")
                layers.setdefault(layer, []).append(poly)
    walk(top, (), 0, 0, 0, "0")
    return layers, instances


def _parts(shape):
    return [shape] if shape.geom_type == "Polygon" else list(shape.geoms)


def solve(spec, out=None):
    path = Path(spec["file"])
    parser = {".gds": _gds, ".gdsii": _gds, ".dxf": _dxf}.get(path.suffix.lower())
    if not parser:
        raise ValueError("Expected DXF or GDSII")
    layers, instances = _flatten(*parser(path, spec))
    island, hole, tolerance = [_number(spec.get(k, 0)) for k in
                               ("min_island_mm2", "min_hole_mm2", "simplify_mm")]
    if not layers or min(island, hole, tolerance) < 0:
        raise ValueError("Expected nonempty layout and nonnegative cleanup thresholds")
    rows, features = [], []
    for layer, polygons in sorted(layers.items()):
        original = union_all(polygons)
        kept = []
        removed = filled = 0
        for part in _parts(original):
            if part.area < island:
                removed += 1
                continue
            rings = [r for r in part.interiors if Polygon(r).area >= hole]
            filled += len(part.interiors)-len(rings)
            kept.append(Polygon(part.exterior, rings))
        clean = union_all(kept)
        if tolerance and kept:
            clean = clean.simplify(tolerance, preserve_topology=True)
        rows.append(dict(layer=layer, primitives=len(polygons), removed_islands=removed,
                         filled_holes=filled, original_mm2=original.area, final_mm2=clean.area,
                         changed_mm2=original.symmetric_difference(clean).area))
        for part in _parts(clean):
            features.append(dict(type="Feature", properties=dict(layer=layer), geometry=mapping(part)))
    result = dict(headline=f"{len(features)} planar regions on {len(layers)} layers",
                  instances=instances, regions=len(features), layers=rows,
                  warnings=["Positive filled masks in local mm. No net assignment, drill semantics or stackup. Cleanup can change electrical connectivity."])
    if out:
        out = Path(out)
        out.mkdir(parents=True, exist_ok=True)
        (out/"planar.geojson").write_text(json.dumps(dict(type="FeatureCollection", features=features),
                                                       allow_nan=False), encoding="utf8")
        report.render(out/"report.html", "Planar CAD import", result, [
            dict(name="Mask area by layer", x=list(range(1, len(rows)+1)), xunit="layer index",
                 yunit="mm²", lines={name: [r[key] for r in rows] for name, key in
                                    [("Original", "original_mm2"), ("Cleaned", "final_mm2")]})])
    return result
