import json
from pathlib import Path
import zipfile

import pytest

from emlab import odb, routes


def spec():
    return json.loads(Path("examples/odb.json").read_text())


def modified(tmp_path, changes):
    settings = spec()
    files = odb._read(settings["file"])
    target = tmp_path/"job.zip"
    with zipfile.ZipFile(target, "w", zipfile.ZIP_DEFLATED) as job:
        for name, data in files.items():
            for key, a, b in changes:
                if name.endswith(key):
                    assert a in data
                    data = data.replace(a, b)
            job.writestr(name, data)
    return dict(settings, file=str(target))


def test_round_trip_and_route(tmp_path):
    result = odb.solve(spec(), tmp_path)
    assert result["net_count"] == 3
    assert result["lines"] == 2
    assert result["max_area_error_mm2"] < 1e-6
    assert result["copper"][-1]["area_mm2"] == pytest.approx(261)
    assert (tmp_path/"stackup.csv").exists() and (tmp_path/"report.html").exists()
    route = routes.extract(dict(board=str(tmp_path/"imported.kicad_pcb"),
                                nets=["DP+", "DP-"], reference_net="GND"))
    assert route["length_mm"] == pytest.approx(26)
    assert route["width_mm"] == pytest.approx(.22)
    assert route["gap_mm"] == pytest.approx(.18)
    assert route["height_mm"] == pytest.approx(.1)
    assert route["er"] == pytest.approx(4)


def test_zip_flashes_hole_and_mixed_units(tmp_path):
    settings = modified(tmp_path, [
        ("top/features", b"F 2", b"ID=616\nF 4\n$1 rect10x15 I\n$2 r200 M"),
        ("top/features", b"4.8 0 P 0\n", b"4.8 0 P 0\nP 4 1 1 P 0 1\nP 6 1 2 P 0 0\n"),
        ("bottom/features", b"SE", b"OB 1 1 H\nOS 3 1\nOS 3 2\nOS 1 2\nOS 1 1\nOE\nSE"),
        ("eda/data", b"FID C 0 1", b"FID C 0 3\nNET PAD\nSNT TRC\nFID C 0 1\nFID C 0 2"),
    ])
    result = odb.solve(settings)
    assert result["pad_flashes"] == 2
    area = {item["net"]: item["area_mm2"] for item in result["copper"]}
    assert area["PAD"] == pytest.approx(.254*.381 + .031413, abs=1e-6)
    assert area["GND"] == pytest.approx(259)


@pytest.mark.parametrize("change,reason", [
    (("top/features", b" P 0", b" N 0"), "positive"),
    (("matrix", b"TYPE=SIGNAL", b"TYPE=DRILL"), "Unsupported board layer"),
    (("eda/data", b"FID C 0 1", b"FID C 0 0"), "Duplicate"),
    (("eda/data", b"NET DP-", b"NET DP+"), "Duplicate"),
    (("eda/data", b"FID C 0 1", b""), "Missing EDA FID"),
    (("top/features", b"F 2", b"F 3"), "count mismatch"),
    (("top/features", b"28 5.2", b"38 5.2"), "outside"),
])
def test_fails_closed(tmp_path, change, reason):
    with pytest.raises(ValueError, match=reason):
        odb.solve(modified(tmp_path, [change]))


def test_zip_paths(tmp_path):
    with zipfile.ZipFile(tmp_path/"bad.zip", "w") as job:
        job.writestr("../matrix/matrix", b"")
    with pytest.raises(ValueError, match="archive path"):
        odb.solve(dict(spec(), file=tmp_path/"bad.zip"))
