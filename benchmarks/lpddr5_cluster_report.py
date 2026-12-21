"""Pin-to-pin changes after embedding the jointly solved DQ via groups."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
import skrf as rf

from emlab import report


def run(root):
    folder=root/"lp5multi/return26_intact"
    out=folder/"clusters"
    data=json.loads((root/"lp5clusters/plans.json").read_text())
    base=rf.Network(str(folder/"multi.s186p"))
    hybrid=rf.Network(str(out/"multi.s186p"))
    with (root/"lp5bus/ports.csv").open() as stream:
        ports=list(csv.DictReader(stream))
    if (not np.array_equal(base.f,hybrid.f) or base.port_names!=hybrid.port_names or
            base.port_names!=[p["signal"]+"_"+p["pin"] for p in ports] or
            not np.all(base.z0==50) or not np.array_equal(base.z0,hybrid.z0)):
        raise ValueError("Grid, reference or port map changed")
    charts=[]
    summary=dict(scope="Same RDQS0 3D transition in both runs. All remaining ports terminated at 50 ohms.",
                 warnings=["Differences between models are not measured crosstalk errors.",
                           "The DQ windows use PEC sheets and include nearby pads without component loads.",
                           "No full-band convergence or hardware qualification of the 12-port solutions."])
    wall_file=root/"lp5clusters/walls.json"
    if wall_file.exists():
        rows=json.loads(wall_file.read_text())
        peak=max(row["checks"][-1]["value"] for row in rows)
        summary["Peak wall sensitivity across sampled local matrices"]=peak
        if peak>.02:
            summary["warnings"].insert(0,"Wall sensitivity exceeds the 0.02 diagnostic limit. Treat transfers as exploratory.")
    rows=[]
    for plan in data["plans"]:
        keys={c["key"] for c in plan["cuts"]}
        for label,near in [("U1 to U1",True),("U1 to J1",False)]:
            candidates=[]
            for i,a in enumerate(ports):
                if a["signal"] not in keys or not a["pin"].startswith("U1."):
                    continue
                for j,b in enumerate(ports):
                    if (b["signal"] not in keys or a["signal"]==b["signal"] or
                            b["pin"].startswith("U1.")!=near):
                        continue
                    delta=abs(hybrid.s[:,j,i]-base.s[:,j,i])
                    peak=int(delta.argmax())
                    candidates.append((float(delta[peak]),i,j))
                    rows.append([plan["vias"][0],label,base.port_names[i],base.port_names[j],
                                 base.f[peak],delta[peak],abs(base.s[peak,j,i]),abs(hybrid.s[peak,j,i])])
            value,i,j=max(candidates)
            name=base.port_names[i]+" to "+base.port_names[j]
            summary[name+" peak complex change"]=value
            charts.append(dict(name=name,x=base.f/1e9,xunit="GHz",yunit="dB",
                               lines={k:20*np.log10(np.maximum(abs(n.s[:,j,i]),1e-15))
                                      for k,n in [("Ideal DQ vias",base),("Joint 3D vias",hybrid)]}))
    with (out/"changes.csv").open("w",newline="") as stream:
        writer=csv.writer(stream)
        writer.writerow(["window","direction","drive","receive","peak_Hz",
                         "peak_complex_change","ideal_magnitude_at_peak","joint_magnitude_at_peak"])
        writer.writerows(rows)
    report.render(out/"report.html","LPDDR5 · largest cross-signal changes per DQ group",summary,charts)
    print(len(rows),"transfers, maximum complex change",max(r[5] for r in rows))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runs",type=Path,default=Path("runs"))
    run(parser.parse_args().runs)
