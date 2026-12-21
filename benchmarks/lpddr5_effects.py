"""Compare matched LPDDR5 bus pins and local transition responses."""
import argparse
import json
from pathlib import Path

import numpy as np
import skrf as rf

from emlab import report


def run(root):
    folder=root/"lp5multi"
    scenarios={"Ideal vias":folder,"3D intact":folder/"return26_intact",
               "3D one open return":folder/"return26_open"}
    summary=dict(scope="RDQS0 from U1 to J1 with all other ports matched. Local via fields include the breakout.",
                 warnings=["Only the first via pair is replaced. Other vias remain ideal.",
                           "The 3D transition uses sheet PEC and local truncated planes. No hardware correlation.",
                           "Opening a return removes its barrel plating and retains lands and the bore."])
    t=np.array([[1,-1,0,0],[0,0,1,-1],[1,1,0,0],[0,0,1,1]])/np.sqrt(2)
    charts=[]
    for title,files in [("Bus",scenarios),("Local transition",{
            "3D intact":root/"lp5/return26_intact","3D one open return":root/"lp5/return26_open"})]:
        responses={}
        for label,directory in files.items():
            n=rf.Network(str(directory/("multi.s186p" if title=="Bus" else "channel.s4p")))
            if title=="Bus":
                pins=["B.RDQS0_P_U1.Y13","B.RDQS0_N_U1.W12","B.RDQS0_P_J1.232","B.RDQS0_N_J1.230"]
            else:
                pins=["near+","near-","far+","far-"]
            indices=[n.port_names.index(pin) for pin in pins]
            if not np.all(n.z0==50):
                raise ValueError("Unexpected reference")
            responses[label]=(n.f,t@n.s[:,indices][:,:,indices]@t.T)
        for name,i,j in [("SDD21",1,0),("SDD11",0,0),("SCD21",3,0),("SCC21",3,2)]:
            curves={k:(f,m[:,i,j]) for k,(f,m) in responses.items()}
            if "Ideal vias" in curves:
                common,idx,jdx=np.intersect1d(curves["Ideal vias"][0],curves["3D intact"][0],return_indices=True)
                charts.append(dict(name=f"{title} {name} · shared frequency samples",x=common/1e9,xunit="GHz",yunit="dB",
                    lines={k:20*np.log10(np.maximum(abs(v[idx if k=="Ideal vias" else jdx]),1e-15))
                           for k,(_,v) in curves.items()}))
            f,x=curves["3D intact"]
            g,y=curves["3D one open return"]
            np.testing.assert_array_equal(f,g)
            summary[title+" "+name+" peak complex change"]=float(abs(y-x).max())
            charts.append(dict(name=f"{title} {name} · effect of open return",x=f/1e9,xunit="GHz",yunit="dB",
                lines={k:20*np.log10(np.maximum(abs(v),1e-15)) for k,(_,v) in curves.items() if k!="Ideal vias"}))
    report.render(folder/"report.html","LPDDR5 RDQS0 · return path sensitivity",summary,charts)
    (folder/"effects.json").write_text(json.dumps(summary,indent=2))
    return summary


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runs",type=Path,default=Path("runs"))
    print(run(parser.parse_args().runs))
