from pathlib import Path
from types import SimpleNamespace
import shutil
import pytest
from emlab.edbbridge import convert


class Fake:
    def __init__(self,**kwargs):
        self.edbpath=kwargs["edbpath"]
        self.nets=SimpleNamespace(power={"GND":1,"VDD":1},signal={},netlist=["VDD","GND"])
        self.closed=False

    def export_to_ipc2581(self,edbpath,ipc_path):
        assert Path(edbpath).exists()
        shutil.copyfile("examples/ipc_vias.xml",ipc_path)

    def close_edb(self):
        self.closed=True


@pytest.mark.parametrize("suffix",[".brd",".aedb"])
def test_stage_and_handoff(tmp_path,suffix):
    path=tmp_path/("coupon"+suffix)
    if suffix==".brd":
        path.write_bytes(b"test double")
    else:
        path.mkdir()
        (path/"edb.def").touch()
    seen=[]
    def factory(**kw):
        assert kw["port"]==41000 and kw["ip_address"]=="example.test"
        assert kw["isreadonly"]==(suffix==".aedb")
        assert Path(kw["edbpath"])!=path
        seen.append(Fake(**kw))
        return seen[-1]
    out=tmp_path/"out"
    r=convert(path,out,settings={"dielectrics":{"CORE":{"er":4.05,"tan_delta":.013}}},
              factory=factory,host="example.test",port=41000)
    assert r["connectivity_accepted"] and seen[0].closed
    assert (out/"imported.kicad_pcb").exists()
    with pytest.raises(FileExistsError):
        convert(path,out,factory=factory)


def test_refuse_net_loss(tmp_path):
    path=tmp_path/"coupon.brd"
    path.touch()
    db=Fake(edbpath=tmp_path/"out/staging/coupon.brd")
    db.nets.netlist.append("Extra")
    with pytest.raises(ValueError,match="discrepancies"):
        convert(path,tmp_path/"out",settings={"dielectrics":{"CORE":{"er":4.05,"tan_delta":.013}}},
                factory=lambda **kwargs:db)
    assert db.closed and not (tmp_path/"out/imported.kicad_pcb").exists()


def test_reject_inside_database(tmp_path):
    path=tmp_path/"coupon.aedb"
    path.mkdir()
    (path/"edb.def").touch()
    with pytest.raises(ValueError):
        convert(path,path/"work",factory=Fake)


def test_local_fallback_preserves_version_and_readonly(monkeypatch, tmp_path):
    import sys
    from emlab.edbbridge import _connect

    def unavailable(**kwargs):
        raise RuntimeError("no local server")

    monkeypatch.setitem(sys.modules, "pyedb.grpc.edb", SimpleNamespace(Edb=unavailable))
    monkeypatch.setitem(sys.modules, "pyedb", SimpleNamespace(Edb=lambda **kw: kw))
    args, backend = _connect(tmp_path, True, "localhost", 0, "2025.2", "auto")
    assert backend.startswith("dotnet")
    assert args == dict(edbpath=str(tmp_path), isreadonly=True, grpc=False, edbversion="2025.2")
    for port, mode in [(9090, "auto"), (0, "grpc")]:
        with pytest.raises(RuntimeError):
            _connect(tmp_path, True, "localhost", port, None, mode)
