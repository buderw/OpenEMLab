"""Hybrid preflight regressions on the synthetic via bank."""
import json
from pathlib import Path

import pytest

from emlab.hybrid import expand


@pytest.fixture
def job(tmp_path):
    spec = json.loads(Path("examples/hybrid.json").read_text())["sections"][0]
    path = tmp_path / "bank.kicad_pcb"
    path.write_bytes(Path(spec["board"]).read_bytes())
    return dict(spec, board=str(path))


def test_explicit_joins(job):
    job.pop("via_margin_mm")
    parts = expand(dict(job, windows_mm=[[1, 3]]))
    assert parts[1]["near_layers"] == ["F.Cu", "In1.Cu"]
    assert parts[1]["far_layers"] == ["B.Cu", "In1.Cu"]
    assert "near_layers" not in job["window"]


@pytest.mark.parametrize("override,match", [
    ({"near_layers": ["B.Cu", "In1.Cu"]}, "near_layers"),
    ({"far_layers": ["B.Cu", "F.Cu"]}, "far_layers"),
    ({"port_mode": "split"}, "port_mode"),
    ({"remove_delay_ps": [1] * 32}, "remove_delay_ps"),
    ({"mesh_mm": False}, "mesh_mm"),
])
def test_window_options(job, override, match):
    with pytest.raises(ValueError, match=match):
        expand(dict(job, window={**job["window"], **override}))


@pytest.mark.parametrize("override,match", [
    ({"line": {"width_mm": .2}}, "width_mm"),
    ({"line": {"reference_net": "other"}}, "reference_net"),
    ({"bounds_mm": [.5, .84, 3.5, 13.7]}, "clips TX1_P"),
    ({"bounds_mm": [.5, .6, 3.5, 13.7]}, "reference coverage"),
    ({"bounds_mm": [.5, False, 3.5, 13.7]}, "coordinates"),
    ({"windows_mm": [[1, 3]]}, "Choose"),
])
def test_bad_settings(job, override, match):
    with pytest.raises(ValueError, match=match):
        expand(dict(job, **override))


def test_broken_signal(job):
    board = Path(job["board"])
    board.write_text(board.read_text().replace("(end 2 1.0)", "(end 1.5 1.0)", 1))
    with pytest.raises(ValueError, match="Disconnected hybrid path for TX1_P"):
        expand(job)


def test_excluded_copper(job):
    board = Path(job["board"])
    board.write_text(board.read_text().rstrip()[:-1] + """
        (net 18 "OTHER")
        (segment (start .65 .5) (end .85 .5) (width .1) (layer "F.Cu") (net 18)))""")
    with pytest.raises(ValueError, match="Excluded copper on OTHER"):
        expand(job)
