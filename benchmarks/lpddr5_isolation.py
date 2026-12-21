"""Check that cutting the trace graph preserves the original uncoupled response."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import skrf as rf

from benchmarks import lpddr5_bus as bus
from benchmarks.lpddr5_coupled import partition,solve
from benchmarks.lpddr5_window import load_board


def check(board,reference,out):
    geometry={}
    groups=list(bus.graph(board,geometry))
    names=[key+"_"+pin for key,pins,*_ in groups for pin in pins]
    ports=[p for _,_,nodes,*_ in groups for p in nodes]
    singles,pairs=partition(groups,geometry)
    loads=[load for group in groups for load in group[4]]
    network=rf.Network(str(reference))
    f=np.linspace(2e8,8e9,40)
    if network.port_names!=names or not np.array_equal(network.f,f) or not np.all(network.z0==50):
        raise ValueError("Reference grid or ports differ")
    isolated={k:bus.propagation(board,f,*k) for k in sorted({e[3:] for g in groups for e in g[3]})}
    # Equal even and odd modes cancel all mutual terms without changing cuts.
    modes={(l,w,gap):[isolated[l,w]]*2 for _,_,l,w,gap,*_ in pairs}
    s,residual=solve(f,ports,singles,pairs,loads,isolated,modes)
    delta=abs(s-network.s)
    i,j,k=np.unravel_index(delta.argmax(),delta.shape)
    result=dict(reference_sha256=hashlib.sha256(reference.read_bytes()).hexdigest(),
                board_sha256=board.digest,entries=delta.size,max_relative_residual=residual,
                max_complex_change=float(delta.max()),peak_hz=float(f[i]),
                peak_ports=[names[j],names[k]])
    out.mkdir(exist_ok=True,parents=True)
    (out/"isolation.json").write_text(json.dumps(result,indent=2,allow_nan=False))
    return result


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("board",type=Path)
    parser.add_argument("--reference",type=Path,default=Path("runs/lp5bus/screen.s186p"))
    parser.add_argument("--out",type=Path,default=Path("runs/lp5coupled"))
    args=parser.parse_args()
    print(check(load_board(args.board),args.reference,args.out))
