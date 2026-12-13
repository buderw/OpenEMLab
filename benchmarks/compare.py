"""Check sensitivity to mesh and open-region approximations on one PEC coupon."""
import json
from pathlib import Path
from emlab import pair, pair3d, network
import numpy as np


def compare():
    spec=json.loads(Path("examples/pair3d.json").read_text())
    spec.update(frequency_hz=[3.1e9,3.2e9,3.3e9],rho_ohm_m=0,thickness_mm=0)
    rows=[]
    for name,solver,settings in [
        ("2D",pair,{"cells_per_height":32,"padding_heights":15}),
        ("3D coarse",pair3d,{"resolution":1,"longitudinal_cells":6}),
        ("3D base",pair3d,{}),
        ("3D longer air region",pair3d,{"padding_heights":10}),
        ("3D finer length",pair3d,{"longitudinal_cells":24})]:
        r=solver.solve({**spec,**settings})
        s=np.array(r["s_real"])+1j*np.array(r["s_imag"])
        summary,t,m=network.analyze(r["frequency_hz"],s,r["z0_ohm"],6400)
        row=dict(case=name,settings=settings,**summary["nyquist"],
                 reciprocity=summary["reciprocity_error"],max_singular=summary["max_singular_value"])
        rows.append(row)
        print(name, *(round(row[key],4) for key in ("insertion_loss_dB","return_loss_near_dB","group_delay_ps")),flush=True)
    Path("benchmarks/comparison.json").write_text(json.dumps(dict(input=spec,results=rows),indent=2),encoding="utf-8")


if __name__=="__main__":
    compare()
