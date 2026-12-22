"""Cross-check field-driven refinement from two independent starting grids."""
import json
from pathlib import Path

import numpy as np
import skrf as rf

from emlab import cutout,report
from benchmarks import teray_filter


def run(root=Path("runs/teray"),passes=7):
    teray_filter.study(root)
    runs={}
    stats={}
    charts=[]
    for pitch in (.95,.75):
        folder=root/f"screen_{pitch}"
        baseline=json.loads((folder/"summary.json").read_text())
        spec=dict(baseline["inputs"],large_mesh=True,max_free_edges=75000,
                  adaptive_mesh=dict(passes=passes,fraction=.5,tolerance=.01,vertical_check=True))
        result=cutout.solve(spec,bus=True)
        result["inputs"]=spec
        result["warnings"].append(baseline["warnings"][-1])
        (folder/"adaptive.json").write_text(json.dumps(result,indent=2))
        s=np.array(result["s_real"])+1j*np.array(result["s_imag"])
        rf.Network(f=result["frequency_hz"],s=s,z0=50).write_touchstone(str(folder/"adaptive.s2p"),form="ri")
        runs[pitch]=s
        history=result["adaptive_mesh"]["history"]
        stats[str(pitch)]=dict(result["adaptive_mesh"])
        check=stats[str(pitch)]["vertical_check"]
        vertical=np.array(check["s_real"])+1j*np.array(check["s_imag"])
        rf.Network(f=result["frequency_hz"],s=vertical,z0=50).write_touchstone(str(folder/"vertical.s2p"),form="ri")
        stats[str(pitch)]["vertical_check"]={k:v for k,v in check.items() if not k.startswith("s_")}
        charts.append(dict(name=f"Vertical sensitivity from {pitch} mm",x=np.array(result["frequency_hz"])/1e9,
                           xunit="GHz",yunit="dB",lines={"Original Z":20*np.log10(abs(s[:,1,0])),
                           "Double Z":20*np.log10(abs(vertical[:,1,0]))}))
        charts.append(dict(name=f"Starting pitch {pitch} mm",x=np.arange(1,len(history)),
                           xunit="pass",yunit="absolute",
                           lines={"Peak complex S change":[r["peak_complex_change"] for r in history[1:]]}))
    a,b=runs.values()
    stats["cross_grid_peak_change"]=float(np.max(abs(a-b)))
    stats["stable_xy"]=bool(all(stats[str(p)]["stable"] for p in runs) and stats["cross_grid_peak_change"]<=.01)
    stats["scope"]="Reduced PEC resonators, five frequencies. Vertical resolution checked separately. Reference planes unverified."
    charts.append(dict(name="Final transmission",x=np.array(result["frequency_hz"])/1e9,xunit="GHz",yunit="dB",
                       lines={f"{p} mm start":20*np.log10(abs(s[:,1,0])) for p,s in runs.items()}))
    report.render(root/"adaptive.html","Filter | adaptive mesh comparison",stats,charts)
    (root/"adaptive.json").write_text(json.dumps(stats,indent=2))
    return stats


if __name__=="__main__":
    print(run())
    from benchmarks.history import refresh
    refresh()
