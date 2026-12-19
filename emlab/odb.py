"""ODB++ archive to planar PCB geometry via the checked IPC geometry adapter."""
from collections import Counter
import math
from pathlib import Path
import re
import tarfile
from tempfile import TemporaryDirectory
import xml.etree.ElementTree as ET
import zipfile

import shapely as sh

from . import ipc, report


def _read(path):
    # No disk extraction, no following links. Bound uncompressed job data.
    files = {}
    remaining = 128 * 1024**2

    def add(name, size, stream):
        nonlocal remaining
        name = name.removeprefix("./").lower()
        if (not name or "\\" in name or set(name.split("/")) & {"", ".", ".."}
                or name in files or ":" in name):
            raise ValueError("Invalid or duplicate ODB archive path")
        if size < 0:
            raise ValueError("Invalid archive size")
        remaining -= size
        if remaining < 0 or len(files) >= 10000:
            raise ValueError("ODB archive exceeds 128 MiB or 10000 files")
        files[name] = stream.read(size + 1)
        if len(files[name]) != size:
            raise ValueError("Archive size mismatch")

    if zipfile.is_zipfile(path):
        with zipfile.ZipFile(path) as job:
            for entry in job.infolist():
                if not entry.is_dir():
                    with job.open(entry) as stream:
                        add(entry.filename, entry.file_size, stream)
    else:
        with tarfile.open(path, "r|*") as job:
            for member in job:
                if member.isdir():
                    continue
                if not member.isfile() or member.issparse():
                    raise ValueError("ODB archive must contain regular files")
                with job.extractfile(member) as stream:
                    add(member.name, member.size, stream)
    roots = [s[:-13] for s in files if s == "matrix/matrix" or s.endswith("/matrix/matrix")]
    if len(roots) != 1:
        raise ValueError("Expected one ODB job with uncompressed matrix/matrix")
    root = roots[0]
    return {k[len(root):]: v for k, v in files.items() if k.startswith(root)}


def _lines(raw):
    for line in raw.decode("utf-8-sig").splitlines():
        line = line.strip()
        if line and not line.startswith("#"):
            yield line


def _matrix(raw):
    layers = {}
    steps = []
    entries = "\n".join(_lines(raw))
    pattern = r"(?m)^(LAYER|STEP)\s*\{([^{}]*)\}"
    if re.sub(pattern, "", entries).strip():
        raise ValueError("Unexpected ODB matrix record")
    for kind, block in re.findall(pattern, entries):
        attrs = {}
        for line in block.strip().splitlines():
            key, eq, value = line.partition("=")
            if not eq or key.strip() in attrs:
                raise ValueError("Malformed matrix property")
            attrs[key.strip()] = value.strip()
        name = attrs["NAME"].lower()
        if kind == "STEP":
            steps.append(name)
        elif attrs["CONTEXT"] == "BOARD":
            role = attrs["TYPE"]
            if role in ("SOLDER_MASK", "SOLDER_PASTE", "SILK_SCREEN", "COMPONENT",
                        "DOCUMENT", "DIELECTRIC", "CONDUCTIVE_PASTE_MASK"):
                continue
            if role not in ("SIGNAL", "POWER_GROUND", "MIXED") or attrs["POLARITY"] != "POSITIVE":
                raise ValueError(f"Unsupported board layer {name} ({role}) or negative polarity")
            row = int(attrs["ROW"])
            if row in layers or name in layers.values():
                raise ValueError("Duplicate matrix copper layer")
            layers[row] = name
        elif attrs["CONTEXT"] != "MISC":
            raise ValueError("Unexpected layer context")
    if len(steps) != 1 or not 2 <= len(layers) <= 32:
        raise ValueError("Supply a single board step with 2 to 32 copper layers")
    return steps[0], [layers[k] for k in sorted(layers)]


def _nets(raw, names):
    layers = []
    mapping = {}
    net = None
    seen = set()
    for line in _lines(raw):
        tokens = line.partition(";")[0].split()
        if not tokens:
            raise ValueError("Empty EDA record")
        if tokens[0] == "LYR":
            if layers:
                raise ValueError("Multiple LYR records")
            layers = [v.lower() for v in tokens[1:]]
        elif tokens[0] == "NET":
            _, net = tokens
            if net in seen:
                raise ValueError('Duplicate EDA net names cannot be merged')
            seen.add(net)
        elif tokens[0] == "PKG":
            net = None
        elif tokens[0] == "FID":
            _, role, layer, number = tokens
            if role != "C" or not net or net.upper() in ("$NONE$", "$NONE", "N/C"):
                raise ValueError("Expected named copper FID on EDA net")
            if not 0 <= int(layer) < len(layers):
                raise ValueError("Unknown EDA layer index")
            key = layers[int(layer)], int(number)
            if key[0] not in names or key in mapping:
                raise ValueError("Duplicate or unrecognized copper FID")
            mapping[key] = net
    return mapping


def _features(raw):
    scale = None
    symbols = {}
    expected = None
    count = 0
    lines = iter(_lines(raw))

    def xy(a, b):
        result = float(a)*scale, float(b)*scale
        if not all(map(math.isfinite, result)):
            raise ValueError("Nonfinite ODB coordinate")
        return result

    for line in lines:
        if line.startswith("UNITS="):
            if scale is not None:
                raise ValueError("Duplicate ODB units")
            scale = {"INCH": 25.4, "MM": 1.0}[line[6:]]
            continue
        if not scale:
            raise ValueError("Explicit feature UNITS=MM or UNITS=INCH required")
        if line.startswith(("@", "&", "ID=")):
            continue
        fields = line.partition(";")[0].split()
        if not fields:
            raise ValueError("Empty feature record")
        tag = fields[0]
        if tag == "F":
            expected = int(fields[1])
            continue
        if tag.startswith("$"):
            _, symbol, *units = fields
            if len(units) > 1 or tag[1:] in symbols:
                raise ValueError("Malformed symbol definition")
            factor = {"M": 1., "I": 25.4}[units[0]] if units else scale
            symbols[tag[1:]] = symbol, factor/1000
            continue
        count += 1
        if tag == "S":
            if len(fields) != 3 or fields[1] != "P":
                raise ValueError("Only positive ODB surfaces supported")
            rings = []
            while True:
                row = next(lines).split()
                if row == ["SE"]:
                    break
                if len(row) != 4 or row[0] != "OB" or row[3] != ("H" if rings else "I"):
                    raise ValueError("Expected single polygon island with optional holes")
                points = [xy(*row[1:3])]
                while True:
                    row = next(lines).split()
                    if row == ["OE"]:
                        break
                    if row[0]=="OC" and len(row)==6 and row[5] in ("Y","N"):
                        points.extend(ipc._curve(points[-1],xy(*row[1:3]),xy(*row[3:5]),row[5]=="Y"))
                    elif row[0]=="OS" and len(row)==3:
                        points.append(xy(*row[1:]))
                    else:
                        raise ValueError("Invalid surface edge")
                if points[-1] != points[0] or len(points) < 4:
                    raise ValueError("Expected closed surface")
                rings.append(points)
            if not rings:
                raise ValueError("Empty surface")
            yield tag, rings
        elif tag in ("P", "L", "A"):
            if tag=="A":
                _, x, y, x2, y2, cx, cy, idx, polarity, _, direction = fields
                if direction not in ("Y","N"):
                    raise ValueError("Expected Y or N for arc direction")
            elif tag == "L":
                _, x, y, x2, y2, idx, polarity, _ = fields
            else:
                _, x, y, idx, polarity, _, orientation = fields
                if int(orientation) not in range(8):
                    raise ValueError("Only orthogonal pad orientations supported")
            if polarity != "P":
                raise ValueError("Only positive features supported")
            shape, unit = symbols[idx]
            match = re.fullmatch(r"(r|s|rect)([0-9.]+)(?:x([0-9.]+))?", shape)
            if not match or (match[1] == "rect") != bool(match[3]):
                raise ValueError("Expected round, square or rectangular symbol")
            w, h = float(match[2])*unit, float(match[3] or match[2])*unit
            if min(w, h) <= 0 or not math.isfinite(w+h):
                raise ValueError("Invalid symbol dimensions")
            a, b = xy(x, y)
            if tag in ("L","A"):
                if match[1] != "r":
                    raise ValueError("Only round line symbols supported")
                arc = (*xy(cx,cy),direction=="Y") if tag=="A" else ()
                yield tag, (a, b, *xy(x2, y2), w, *arc)
            else:
                if int(orientation) % 2:
                    w, h = h, w
                patch = (sh.Point(a, b).buffer(w/2, quad_segs=64) if match[1] == "r"
                         else sh.box(a-w/2, b-h/2, a+w/2, b+h/2))
                yield tag, [patch.exterior.coords]
        else:
            raise ValueError(f"Unsupported ODB feature {tag}")
    if expected is not None and expected != count:
        raise ValueError("Feature count mismatch")


def _rings(parent, rings):
    for i, ring in enumerate(rings):
        poly = ET.SubElement(parent, "Cutout" if i else "Polygon")
        for j, (x, y) in enumerate(ring):
            ET.SubElement(poly, "PolyStepSegment" if j else "PolyBegin", x=str(x), y=str(y))


def _convert(files, spec):
    step, names = _matrix(files["matrix/matrix"])
    base = f"steps/{step}/"
    if base+"stephdr.z" in files:
        raise ValueError("Compressed step headers unsupported")
    if b"STEP-REPEAT" in files.get(base+"stephdr", b"").upper():
        raise ValueError("Step repeats unsupported")
    nets = _nets(files[base+"eda/data"], names)
    stack = spec["stackup"]
    if len(stack) != 2*len(names)-1 or [r["name"].lower() for r in stack[::2]] != names:
        raise ValueError(f"Supply alternating stackup matching matrix copper order {names}")
    materials = {}
    xml = ET.Element("IPC-2581", xmlns="http://webstds.ipc.org/2581", revision="C")
    ecad = ET.SubElement(xml, "Ecad", name=step)
    ET.SubElement(ecad, "CadHeader", units="MILLIMETER")
    data = ET.SubElement(ecad, "CadData")
    thickness = str(sum(float(item["thickness_mm"]) for item in stack))
    buildup = ET.SubElement(data, "Stackup", name="Stack", overallThickness=thickness)
    group = ET.SubElement(buildup, "StackupGroup", thickness=thickness)
    for i, row in enumerate(stack):
        name = row["name"].lower()
        if i % 2:
            materials[name] = dict(er=row["er"], tan_delta=row["tan_delta"])
        side = "TOP" if i == 0 else "BOTTOM" if i == len(stack)-1 else "INTERNAL"
        ET.SubElement(data, "Layer", name=name, side=side, polarity="POSITIVE",
                      layerFunction="DIELCORE" if i % 2 else "CONDUCTOR")
        ET.SubElement(group, "StackupLayer", layerOrGroupRef=name, thickness=str(row["thickness_mm"]))
    board = ET.SubElement(data, "Step", name=step, type="BOARD")
    ET.SubElement(board, "Datum", x="0", y="0")
    profile = list(_features(files[base+"profile"]))
    if len(profile) != 1 or profile[0][0] != "S":
        raise ValueError("Expected single surface in profile")
    _rings(ET.SubElement(board, "Profile"), profile[0][1])
    counts = Counter()
    for layer in names:
        block = ET.SubElement(board, "LayerFeature", layerRef=layer)
        for i, (tag, obj) in enumerate(_features(files[base+f"layers/{layer}/features"])):
            if (layer, i) not in nets:
                raise ValueError(f"Missing EDA FID for {layer} feature {i}")
            group = ET.SubElement(block, "Set", net=nets.pop((layer, i)))
            feature = ET.SubElement(group, "Features")
            counts[tag] += 1
            if tag in ("L","A"):
                a, b, c, d, width = map(str, obj[:5])
                attrs = dict(centerX=str(obj[5]),centerY=str(obj[6]),clockwise=str(obj[7]).lower()) if tag=="A" else {}
                line = ET.SubElement(feature, "Arc" if attrs else "Line", startX=a, startY=b, endX=c, endY=d, **attrs)
                ET.SubElement(line, "LineDesc", lineEnd="ROUND", lineWidth=width)
            else:
                _rings(ET.SubElement(feature, "Contour"), obj)
    if nets:
        raise ValueError("EDA FID refers to absent copper")
    return xml, materials, counts, step


def solve(spec, out=None):
    try:
        xml, materials, counts, step = _convert(_read(spec["file"]), spec)
    except KeyError as exc:
        raise ValueError(f"Missing ODB file, stack setting or unsupported reference {exc}") from exc
    except (tarfile.TarError, zipfile.BadZipFile, EOFError, RuntimeError) as exc:
        raise ValueError("Invalid ODB archive or incomplete feature data") from exc
    with TemporaryDirectory() as tmp:
        path = Path(tmp)/"geometry.xml"
        ET.ElementTree(xml).write(path, encoding="utf-8")
        result = ipc.solve(dict(file=str(path), dielectrics=materials), out)
    result.update(step=step, arcs=counts["A"], lines=counts["L"], pad_flashes=counts["P"], surfaces=counts["S"])
    result["warnings"] = [
        "Planar ODB++ simulation subset. Coordinates reflect Y. Stack dimensions and materials come from study JSON.",
        "Flashes are copper contours without pin IDs. No component or mask model. Check connectivity before solving."
    ]
    if out is not None:
        report.render(Path(out)/"report.html", "ODB++ planar copper import", result, [])
    return result
