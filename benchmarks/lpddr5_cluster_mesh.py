"""Three-frequency branch convergence diagnostic. Never replaces source fields."""
import argparse
import json
from pathlib import Path

import numpy as np

from emlab import acceptance as si,cutout


def run(folder,*,resume=False):
    plans=json.loads((folder/"plans.json").read_text())["plans"]
    rows=[]
    for plan in plans:
        name=plan["vias"][0]
        case=folder/name
        prior=json.loads((case/"field.json").read_text())
        indices=[0,5,10]
        f=np.array(prior["frequency_hz"])[indices]
        a=(np.array(prior["s_real"])+1j*np.array(prior["s_imag"]))[indices]
        for step,air in [(.06,6),(.045,8)]:
            spec=dict(plan["spec"],max_dielectric_step_mm=step,air_cells=air,
                      frequency_hz=f.tolist(),factorization="auto")
            saved=case/f"refined{air}.json"
            if resume and saved.exists():
                r=json.loads(saved.read_text())
                if r["frequency_hz"]!=spec["frequency_hz"]:
                    raise ValueError("Refinement grid changed")
            else:
                r=cutout.solve(spec,bus=True)
            if r["ports"] and [(p["net"],p["signal"],p["end"]) for p in r["ports"]]!=[
                    (p["net"],p["signal"],p["end"]) for p in prior["ports"]]:
                raise ValueError("Port assignment changed")
            b=np.array(r["s_real"])+1j*np.array(r["s_imag"])
            delta=abs(a-b)
            i,j,k=np.unravel_index(delta.argmax(),delta.shape)
            checks=si.integrity(f,b,r["max_relative_residual"])
            checks.append(si.check("Peak absolute matrix change",delta[i,j,k],.02,f[i]))
            rows.append(dict(name=name,step_mm=step,checks=checks,drive=int(k+1),receive=int(j+1),
                             tetrahedra=r["mesh"]["tetrahedra"]))
            print(name,step,delta.max(),flush=True)
            (case/f"refined{air}.json").write_text(json.dumps(r,allow_nan=False))
            (folder/"mesh.json").write_text(json.dumps(rows,indent=2))
            a=b


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--folder",type=Path,default=Path("runs/lp5clusters"))
    parser.add_argument("--resume",action="store_true",help="Reuse prior refinements for unchanged windows")
    args=parser.parse_args()
    run(args.folder,resume=args.resume)
