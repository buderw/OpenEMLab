"""Explicit local CLI for trusted external HSPICE batch runs."""
import argparse
import json
import math
from pathlib import Path
import re
import subprocess
from . import circuit


def deck(spec):
    if set(spec)-{"devices","file","probe","ac","transient"}:
        raise ValueError("Unsupported analysis options")
    _,nodes,_,lines=circuit._read(spec)
    probe=[str(n).lower() for n in spec["probe"]]
    if len(probe)!=2 or probe[0]==probe[1] or any(n not in nodes+["0"] for n in probe):
        raise ValueError("Select two different known nodes")
    pair=",".join(probe)
    lines=lines[:-1]+[".op"]
    if "ac" in spec:
        params=spec["ac"]
        start,stop=float(params["start_hz"]),float(params["stop_hz"])
        grid=circuit._grid(start,stop,params["points"],True)
        lines.extend([f".ac lin {len(grid)} {start:.16g} {stop:.16g}",
                      f".print ac vm({pair}) vp({pair})"])
    if "transient" in spec:
        params=spec["transient"]
        stop=float(params["stop_s"])
        grid=circuit._grid(0.,stop,params["points"],False)
        lines.extend([f".tran {grid[1]:.16g} {stop:.16g}",f".print tran v({pair})"])
    if any(len(line)>120 for line in lines):
        raise ValueError("Shorten device lines to 120 characters")
    return "\n".join(lines+[".end",""])


def batch(spec,folder,*,executable=None,timeout_s=120):
    """Export only unless an explicit absolute executable is supplied separately."""
    data=deck(spec)
    if not math.isfinite(timeout_s) or timeout_s<=0:
        raise ValueError("Use positive timeout")
    if executable is not None:
        exe=Path(executable)
        if not exe.is_absolute() or not exe.is_file() or exe.suffix.lower() in (".bat",".cmd"):
            raise ValueError("Supply a trusted absolute HSPICE binary path")
    root=Path(folder).resolve()
    root.mkdir(exist_ok=False,parents=True)
    source=root/"study.sp"
    source.write_text(data,encoding="ascii")
    if executable is None:
        return source
    command=[str(exe),"-i",source.name,"-o","study"]
    with (root/"console.txt").open("wb") as log:
        subprocess.run(command,cwd=root,stdin=subprocess.DEVNULL,stdout=log,stderr=subprocess.STDOUT,
                       creationflags=getattr(subprocess,"CREATE_NO_WINDOW",0),
                       timeout=timeout_s,check=True,shell=False)
    path=root/"study.lis"
    if not path.is_file() or not path.stat().st_size:
        raise RuntimeError("HSPICE did not produce a listing")
    listing=path.read_text(encoding="utf8",errors="replace")
    if re.search(r"\*\*\s*(?:fatal|error)\s*\*\*|job aborted",listing,re.I):
        raise RuntimeError("Check HSPICE listing for errors")
    return path


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("input",type=Path)
    parser.add_argument("out",type=Path)
    parser.add_argument("--executable",type=Path)
    parser.add_argument("--timeout",type=float,default=120)
    args=parser.parse_args()
    print(batch(json.loads(args.input.read_text(encoding="utf-8-sig")),args.out,
                executable=args.executable,timeout_s=args.timeout))
