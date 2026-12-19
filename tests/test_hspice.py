import json
from pathlib import Path
import pytest
from emlab import hspice


def example():
    return json.loads(Path("examples/circuit.json").read_text())


def test_deck(tmp_path):
    path=hspice.batch(example(),tmp_path/"job")
    deck=path.read_text()
    assert ".ac lin 601 1000 1000000000" in deck
    assert ".print ac vm(load,0) vp(load,0)" in deck
    assert ".print tran v(load,0)" in deck
    assert deck.endswith(".end\n")
    with pytest.raises(FileExistsError):
        hspice.batch(example(),tmp_path/"job")


def test_external_mock(tmp_path,monkeypatch):
    exe=tmp_path/"hspice.exe"
    exe.touch()
    text=["simulated listing","**error** failure"]
    def simulate(argv,**kwargs):
        assert argv==[str(exe),"-i","study.sp","-o","study"]
        assert kwargs["check"] and not kwargs["shell"]
        (kwargs["cwd"]/"study.lis").write_text(text.pop(0))
    monkeypatch.setattr(hspice.subprocess,"run",simulate)
    assert hspice.batch(example(),tmp_path/"a",executable=exe).name=="study.lis"
    with pytest.raises(RuntimeError):
        hspice.batch(example(),tmp_path/"b",executable=exe)


@pytest.mark.parametrize("bad",[dict(executable="test"),dict(devices=[".include other.sp"]),
                               dict(probe=["load","garbage"]),dict(ac=dict(points=2,start_hz=5,stop_hz=1))])
def test_validation(bad):
    with pytest.raises(ValueError):
        hspice.deck(dict(example(),**bad))
