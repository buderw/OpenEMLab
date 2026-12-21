"""Synthetic readback check. This does not use measured LPDDR5 data."""
from pathlib import Path
import json

import numpy as np
import skrf as rf

from benchmarks.vna_ports import compare


def run(root):
    folder=root/"lp5multi/return26_intact/clusters/strobes"
    out=root/"vna_ports/synthetic"
    out.mkdir(parents=True,exist_ok=True)
    path=folder/"multi.s186p"
    n=rf.Network(str(path))
    pins=["B.RDQS0_P_U1.Y13","B.RDQS0_N_U1.W12","B.RDQS0_P_J1.232","B.RDQS0_N_J1.230"]
    ids=[n.port_names.index(pin) for pin in pins]
    # Independent matched extraction by scikit-rf.
    reduced=rf.network.subnetwork(n,ids)
    reduced.write_touchstone(str(out/"synthetic"),form="ri")
    spec=dict(simulation=str(path),measurement=str(out/"synthetic.s4p"),ports=pins,default_load=50,
              terms=dict(SDD21=dict(kind="through",drive=[1,2],receive=[3,4]),
                         SDD11=dict(kind="reflection",drive=[1,2],receive=[1,2]),
                         SDD22=dict(kind="reflection",drive=[3,4],receive=[3,4])),
              synthetic=True)
    (out/"spec.json").write_text(json.dumps(spec,indent=2))
    result=compare(spec,out)
    values=np.genfromtxt(out/"comparison.csv",delimiter=",",skip_header=1)
    for j in (1,5,9):
        np.testing.assert_allclose(values[:,j:j+2],values[:,j+2:j+4],atol=1e-12,rtol=0)
    return result


if __name__=="__main__":
    print(run(Path("runs"))["samples"])
