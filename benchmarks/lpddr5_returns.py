"""RDQS0 via-field and return-barrel sensitivity on matching meshes."""
import argparse
import json
from pathlib import Path
import subprocess
import sys

import numpy as np
import skrf as rf

from emlab import acceptance as si


def run(folder,backend):
    base=json.loads((folder/"step40.json").read_text())
    result={}
    previous={}
    for pitch in (.35,.30,.26):
        intact=None
        for label,opens in [("intact",[]),("open",["via1"])]:
            name=f"return{round(pitch*100)}_{label}"
            spec=dict(base,mesh_mm=pitch,open_return_barrels=opens,backend=backend,
                      max_tetrahedra=300000,max_free_edges=340000,factorization="recycled")
            path=folder/(name+".json")
            path.write_text(json.dumps(spec,indent=2))
            subprocess.run([sys.executable,"-m","emlab","cutout",str(path),"-o",str(folder/name)],
                           stdout=subprocess.DEVNULL,check=True)
            summary=json.loads((folder/name/"summary.json").read_text())
            net=rf.Network(str(folder/name/"channel.s4p"))
            if net.port_names!=["near+","near-","far+","far-"] or not np.array_equal(net.f,base["frequency_hz"]):
                raise ValueError("Unexpected port order or grid")
            t=np.array([[1,-1,0,0],[0,0,1,-1],[1,1,0,0],[0,0,1,1]])/np.sqrt(2)
            mixed=t@net.s@t.T
            count=summary["mesh"]["tetrahedra"]
            data=dict(tetrahedra=count,checks=si.integrity(net.f,net.s,summary["max_relative_residual"]))
            for metric,x in {"near_P_to_N":net.s[:,1,0],"far_P_to_N":net.s[:,3,0],
                             "SDD11":mixed[:,0,0],"SDD21":mixed[:,1,0],"SCD21":mixed[:,3,0],
                             "SCC21":mixed[:,3,2]}.items():
                data[metric+"_dB"]=(20*np.log10(np.maximum(abs(x),1e-15))).tolist()
            if label in previous:
                data["refinement"]=si.convergence(net.f,previous[label][:,:2,:2],mixed[:,:2,:2])
                data["peak_mixed_change"]=float(abs(mixed-previous[label]).max())
            previous[label]=mixed
            if not opens:
                intact=mixed
                baseline=count
            else:
                if count!=baseline:
                    raise ValueError("Mesh changed in fault case")
                data["fault_peak_change"]={k:float(abs((mixed-intact)[:,i,j]).max())
                    for k,i,j in [("SDD11",0,0),("SDD21",1,0),("SCD21",3,0),("SCC21",3,2)]}
            result[name]=data
            (folder/"returns.json").write_text(json.dumps(dict(frequency_hz=net.f.tolist(),
                cases=result),indent=2,allow_nan=False))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--folder",type=Path,default=Path("runs/lp5"))
    parser.add_argument("--backend",choices=["auto","cpu","cuda"],default="auto")
    args=parser.parse_args()
    run(args.folder,args.backend)
