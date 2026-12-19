import json
from pathlib import Path
import struct

import pytest
from shapely.geometry import shape

from emlab import cadbridge


def test_import_and_cleanup(tmp_path):
    spec = json.loads(Path("examples/cadbridge.json").read_text())
    result = cadbridge.solve(spec, tmp_path)
    assert result["instances"] == 2
    pads, plane = result["layers"]
    assert pads["removed_islands"] == 1
    assert pads["final_mm2"] == 4
    assert plane["filled_holes"] == 1
    assert plane["changed_mm2"] == pytest.approx(.01)
    assert plane["final_mm2"] == 10
    features = json.loads((tmp_path/"planar.geojson").read_text())["features"]
    assert sorted(shape(f["geometry"]).bounds for f in features) == [
        (0, 0, 2, 1), (0, 0, 5, 2), (4, 0, 5, 2)]
    assert (tmp_path/"report.html").exists()
    raw = cadbridge.solve({"file": spec["file"]})
    assert raw["regions"] == 4
    assert all(row["changed_mm2"] == 0 for row in raw["layers"])


@pytest.mark.parametrize("old,new", [
    ("CIRCLE", "ARC"), ("70\n1\n10", "70\n0\n10"),
    ("2\nPAD\n10\n5", "2\nUNKNOWN\n10\n5"),
    ("$INSUNITS\n70\n4", "$INSUNITS\n70\n0")])
def test_unsupported_dxf(tmp_path, old, new):
    p = tmp_path/"bad.dxf"
    p.write_text(Path("examples/cadbridge.dxf").read_text().replace(old, new))
    with pytest.raises(ValueError):
        cadbridge.solve({"file": p})


def record(tag, data=b""):
    return struct.pack(">HH", len(data)+4, tag)+data


def library():
    # GDS base-16 floating point encodings for .001 user units and 1 nm.
    units = bytes.fromhex("3e4189374bc6a7f0 3944b82fa09b5a54")
    date = struct.pack(">12h", *([2020, 1, 1, 0, 0, 0]*2))
    coords = struct.pack(">10i", 0, 0, 10000, 0, 10000, 2000, 0, 2000, 0, 0)
    return b"".join([
        record(2, b"\x02X"), record(0x0102, date), record(0x0206, b"DEMO"),
        record(0x0305, units), record(0x0502, date), record(0x0606, b"CELL"),
        record(0x0800), record(0x0d02, b"\x00\x03"), record(0x0e02, bytes(2)),
        record(0x1003, coords), record(0x1100), record(0x0700),
        record(0x0502, date), record(0x0606, b"MAIN"), record(0x0a00),
        record(0x1206, b"CELL"), record(0x1a01, bytes(2)),
        record(0x1c05, bytes.fromhex("425a000000000000")),
        record(0x1003, struct.pack(">ii", 3000, -1000)), record(0x1100),
        record(0x0700), record(0x0400)])


def test_gds_reference_and_units(tmp_path):
    path = tmp_path/"test.gds"
    path.write_bytes(library())
    result = cadbridge.solve(dict(file=path), tmp_path)
    assert result["instances"] == 1
    assert result["layers"][0]["layer"] == "3/0"
    assert result["layers"][0]["original_mm2"] == pytest.approx(.01*.002)
    feature = json.loads((tmp_path/"planar.geojson").read_text())["features"][0]
    assert shape(feature["geometry"]).bounds == pytest.approx((.001, -.001, .003, .009))
    assert cadbridge.solve(dict(file=path, top="CELL"))["instances"] == 0


def test_reject_incomplete_or_unsupported_stream(tmp_path):
    path = tmp_path/"test.gds"
    for data in (library()[:-1], library().replace(record(0x0800), record(0x0900)),
                 library().replace(record(0x1206, b"CELL"), record(0x1206, b"MAIN"))):
        path.write_bytes(data)
        with pytest.raises(ValueError):
            cadbridge.solve(dict(file=path, top="MAIN"))
