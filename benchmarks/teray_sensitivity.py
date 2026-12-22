"""One-factor experiments on the saved four-layer refined filter model."""
import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import subprocess
import time

import numpy as np
import skrf as rf

from emlab import cutout


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def revision():
    try:
        return subprocess.check_output(["git","rev-parse","HEAD"],text=True).strip()
    except (OSError,subprocess.CalledProcessError):
        return None


def run(case,root=Path("runs/teray")):
    baseline=root/"filter4_result_refined.json"
    spec=json.loads(baseline.read_text())["inputs"]
    layout=root/"filter4.kicad_pcb"
    text=layout.read_text()
    if spec["port_mode"]!="single" or not spec.get("refine") or text.count("(epsilon_r 3.66)")!=1:
        raise ValueError("Expected the published filter4 refined baseline")
    er={"lower":3.477,"higher":3.843,"ports":3.66,"repeat":3.66}[case]
    start=datetime.now(timezone.utc)
    folder=root/"experiments"/(start.strftime("%Y%m%dT%H%M%S%fZ")+"_"+case)
    folder.mkdir(exist_ok=False,parents=True)
    board=folder/"input.kicad_pcb"
    board.write_text(text.replace("(epsilon_r 3.66)",f"(epsilon_r {er})"))
    spec.update(board=str(board),port_mode="quasi_tem" if case=="ports" else "single")
    meta=dict(case=case,started=start.isoformat(),revision=revision(),er=er,inputs=spec,
              baseline_sha256=digest(baseline),layout_sha256=digest(board),measurement_sha256=digest(root/"10GBPF.s2p"),
              source_sha256={p.name:digest(p) for p in [Path(__file__),*sorted(Path("emlab").glob("*.py"))]},
              status="running")
    def save():
        tmp=folder/"run.tmp"
        tmp.write_text(json.dumps(meta,indent=2))
        tmp.replace(folder/"run.json")
    save()
    clock=time.perf_counter()
    try:
        result=cutout.solve(spec,bus=True)
        s=np.array(result["s_real"])+1j*np.array(result["s_imag"])
        sim=rf.Network(f=result["frequency_hz"],s=s,z0=50)
        sim.write_touchstone(str(folder/"prediction.s2p"),form="ri")
        result["inputs"]=spec
        path=folder/"result.json"
        path.write_text(json.dumps(result,indent=2,allow_nan=False))
        meta.update(status="complete",result_sha256=digest(path))
        print(case,sim.s_db[:,1,0],flush=True)
    except Exception as exc:
        meta.update(status="failed",error=str(exc))
        raise
    finally:
        meta.update(seconds=time.perf_counter()-clock,finished=datetime.now(timezone.utc).isoformat())
        save()
        if root==Path("runs/teray"):
            from benchmarks.history import refresh
            refresh()
    return folder


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case",choices=["lower","higher","ports","repeat"])
    run(parser.parse_args().case)
