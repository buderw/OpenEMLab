"""Compare a joined RDQS window with sections using the same transverse extent."""
import argparse
import json
from pathlib import Path
import subprocess
import sys


def cases(source,backend):
    common=dict(source,mesh_mm=.35,max_dielectric_step_mm=.08,air_cells=4,
                max_free_edges=340000,max_tetrahedra=300000,backend=backend,
                factorization="recycled",bisect_mesh=True)
    yield "joined80",common
    top=["F.Cu","In1.Cu"]
    for name,left,right,near,far in [
        ("wideleft",0,1.56,common["near_layers"],top),
        ("widemiddle",1.56,4.98,top,top),
        ("wideright",4.98,7.53,top,common["far_layers"])]:
        yield name,dict(common,bounds_mm=[left,0,right,3.51],near_layers=near,far_layers=far)


def run(folder,backend):
    source=json.loads((folder/"joined/fine.json").read_text())
    def execute(kind,name,spec):
        path=folder/(name+".json")
        path.write_text(json.dumps(spec,indent=2))
        subprocess.run([sys.executable,"-m","emlab",kind,str(path),"-o",str(folder/name)],
                       stdout=subprocess.DEVNULL,check=True)
    blocks=[]
    for name,spec in cases(source,backend):
        execute("cutout",name,spec)
        if name!="joined80":
            blocks.append(dict(file=(folder/name/"channel.s4p").as_posix(),order=[1,2,3,4]))
    execute("cascade","widesplit",dict(segments=blocks))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--folder",type=Path,default=Path("runs/lp5"))
    parser.add_argument("--backend",choices=["auto","cpu","cuda"],default="auto")
    args=parser.parse_args()
    run(args.folder,args.backend)
