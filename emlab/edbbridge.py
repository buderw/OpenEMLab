"""Explicit local CLI for PyEDB import. Never start a vendor tool from the web API."""
import argparse
import hashlib
import json
from pathlib import Path
import shutil

from . import ipc, report


def _write(path,data):
    path.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n",encoding="utf8")


def inventory(db):
    nets=db.nets
    names=sorted(nets.netlist)
    if not names or any(not isinstance(n,str) or not n.strip() for n in names):
        raise ValueError("EDB returned no named nets or contains unnamed nets.")
    power=set(nets.power)
    signal=set(nets.signal)
    if power & signal or not power|signal <= set(names):
        raise ValueError("Inconsistent EDB net classifications.")
    return dict(net_count=len(names),power=sorted(power),signal=sorted(signal),
                unclassified=sorted(set(names)-power-signal),nets=names)


def convert(source,out,*,settings=None,host="localhost",port=0,version=None,factory=None):
    """Open a private staging copy on a local or shared filesystem."""
    src=Path(source).resolve(strict=True)
    folder=Path(out).resolve()
    board=src.suffix.lower()==".brd" and src.is_file()
    if not board and not (src.suffix.lower()==".aedb" and (src/"edb.def").is_file()):
        raise ValueError("Supply an Allegro .brd or .aedb directory containing edb.def.")
    if folder.is_relative_to(src) or not host or not 0<=port<=65535:
        raise ValueError("Check project location and endpoint.")
    if host not in ("localhost","127.0.0.1","::1") and not port:
        raise ValueError("Supply an explicit port for an existing remote service.")
    if settings is not None and set(settings)-{"dielectrics"}:
        raise ValueError("Only IPC dielectric overrides are accepted.")
    if factory is None:
        from pyedb.grpc.edb import Edb
        factory=Edb
    folder.mkdir(parents=True,exist_ok=False)
    stage=folder/"staging"
    stage.mkdir()
    target=stage/src.name
    if board:
        shutil.copy2(src,target)
    else:
        shutil.copytree(src,target)
    db=factory(edbpath=str(target),isreadonly=not board,ip_address=host,port=port,version=version)
    try:
        summary=inventory(db)
        summary["format"]="Allegro" if board else "AEDB"
        summary["warnings"]=["Net inventory only. Verify stackup, pin assignments, plane polarity and padstacks before simulation."]
        _write(folder/"inventory.json",summary)
        report.render(folder/"report.html","EDB net inventory",summary,[])
        if settings is not None:
            xml=folder/"translation.xml"
            edbpath=Path(db.edbpath).resolve(strict=True)
            if not edbpath.is_relative_to(stage):
                raise ValueError("Translator did not open the staged project.")
            db.export_to_ipc2581(edbpath=str(edbpath),ipc_path=str(xml))
            if not xml.is_file() or not xml.stat().st_size:
                raise ValueError("Translator did not create the requested XML.")
    finally:
        db.close_edb()
    if settings is not None:
        # Only publish a board once every imported net is accounted for.
        check=folder/"geometry"
        result=ipc.solve(dict(settings,file=str(xml)),check)
        names={row["net"] for row in result["copper"]}
        diff=sorted(set(summary["nets"])^names)
        summary.update(net_difference=diff,split_nets=result["split_nets"],unresolved=result["unresolved"],
                       xml_sha256=hashlib.sha256(xml.read_bytes()).hexdigest())
        accepted=not any([diff,result["split_nets"],result["unresolved"]])
        summary["connectivity_accepted"]=accepted
        summary["warnings"]=["Geometry and connectivity checks do not establish electrical equivalence."]
        _write(folder/"inventory.json",summary)
        report.render(folder/"report.html","EDB translation audit",summary,[])
        if not accepted:
            raise ValueError("Review net discrepancies, split nets or unresolved terminals in inventory.json.")
        shutil.copyfile(check/"imported.kicad_pcb",folder/"imported.kicad_pcb")
    return summary


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("source")
    p.add_argument("--out",required=True)
    p.add_argument("--host",default="localhost")
    p.add_argument("--port",type=int,default=0)
    p.add_argument("--version")
    p.add_argument("--ipc-settings",type=Path)
    a=p.parse_args()
    cfg=json.loads(a.ipc_settings.read_text(encoding="utf-8-sig")) if a.ipc_settings else None
    print(convert(a.source,a.out,settings=cfg,host=a.host,port=a.port,version=a.version))
