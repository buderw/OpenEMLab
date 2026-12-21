"""Compare first-order radiation and magnetic walls on the same DQ volume."""
import json
from pathlib import Path

import numpy as np

from emlab import cutout,acceptance as si


def run(folder):
    rows=[]
    for plan in json.loads((folder/"plans.json").read_text())["plans"]:
        name=plan["vias"][0]
        case=folder/name
        base=json.loads((case/"field.json").read_text())
        indices=[0,6,10]
        f=np.array(base["frequency_hz"])[indices]
        a=(np.array(base["s_real"])+1j*np.array(base["s_imag"]))[indices]
        r=cutout.solve(dict(plan["spec"],frequency_hz=f.tolist(),sidewalls="radiation"),bus=True)
        b=np.array(r["s_real"])+1j*np.array(r["s_imag"])
        if r["ports"]!=base["ports"] or r["mesh"]["tetrahedra"]!=base["mesh"]["tetrahedra"]:
            raise ValueError("Changed mesh or port configuration")
        changes=abs(a-b)
        checks=si.integrity(f,b,r["max_relative_residual"])
        checks.append(si.peak("Wall sensitivity",changes.max(axis=(1,2)),.02,f))
        rows.append(dict(name=name,checks=checks))
        print(name,changes.max(),flush=True)
        (case/"radiation.json").write_text(json.dumps(r,allow_nan=False))
        (folder/"walls.json").write_text(json.dumps(rows,indent=2))


if __name__=="__main__":
    run(Path("runs/lp5clusters"))
