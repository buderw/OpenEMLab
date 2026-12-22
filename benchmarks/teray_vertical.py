"""Select vertical planes by residual after planar adaptation on two starting grids."""
from pathlib import Path
import json
import numpy as np
import skrf as rf
from emlab import cutout, report


def run(root=Path("runs/teray")):
    lines={}
    stats={}
    results=[]
    for pitch in (.95,.75):
        folder=root/f"screen_{pitch}"
        spec=json.loads((folder/"summary.json").read_text())["inputs"]
        spec.update(large_mesh=True,max_tetrahedra=85000,max_free_edges=95000,
                    adaptive_mesh=dict(passes=7,fraction=.5,tolerance=.01,vertical_passes=4))
        r=cutout.solve(spec,bus=True)
        r["inputs"]=spec
        (folder/"slabs.json").write_text(json.dumps(r,indent=2))
        s=np.array(r["s_real"])+1j*np.array(r["s_imag"])
        results.append(s)
        n=rf.Network(f=r["frequency_hz"],s=s,z0=50)
        n.write_touchstone(str(folder/"slabs.s2p"),form="ri")
        lines[str(pitch)+" mm"]=n.s_db[:,1,0]
        stats[str(pitch)]=r["adaptive_mesh"]
    stats["peak_complex_difference"]=float(abs(results[0]-results[1]).max())
    stats["scope"]="Reduced PEC filter. Check both XY and Z changes before interpreting results."
    (root/"slabs.json").write_text(json.dumps(stats,indent=2))
    report.render(root/"slabs.html","Filter | local vertical refinement",stats,
                  [dict(name="Transmission",x=n.f/1e9,xunit="GHz",yunit="dB",lines=lines)])
    print(stats["peak_complex_difference"],lines)


if __name__=="__main__":
    run()
    from benchmarks.history import refresh
    refresh()
