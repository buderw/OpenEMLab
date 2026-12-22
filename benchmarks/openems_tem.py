"""Headless openEMS time-domain TEM propagation control between voltage probes."""
import json
import os
from pathlib import Path
import numpy as np
from CSXCAD import ContinuousStructure
from openEMS import openEMS


def run(step):
    spec=json.loads(Path("examples/wave.json").read_text())
    f=np.array(spec["frequency_hz"])
    a,b,length=[spec[k] for k in ("width_mm","height_mm","length_mm")]
    folder=Path(f"runs/tem_order/fdtd_{step}").resolve()
    folder.mkdir(parents=True,exist_ok=True)
    fd=openEMS(NrTS=100000,EndCriteria=1e-7)
    fd.SetGaussExcite(1.75e9,1.28e9)
    fd.SetBoundaryCond(["PMC","PMC","PEC","PEC","PML_12","PML_12"])
    csx=ContinuousStructure()
    fd.SetCSX(csx)
    mesh=csx.GetGrid()
    mesh.SetDeltaUnit(.001)
    mesh.AddLine("x",np.linspace(0,a,5))
    mesh.AddLine("y",np.linspace(0,b,5))
    mesh.AddLine("z",np.arange(-24,length+24+step/2,step))
    csx.AddMaterial("substrate",epsilon=spec["er"]).AddBox([0,0,-24],[a,b,length+24])
    csx.AddExcitation("source",exc_type=0,exc_val=[0,1,0]).AddBox([0,0,-9],[a,b,-9])
    for i,z in enumerate([0,length]):
        csx.AddProbe("voltage"+str(i),0).AddBox([a/2,0,z],[a/2,b,z])
    cwd=Path.cwd()
    try:
        fd.Run(str(folder),verbose=0,numThreads=1)
    finally:
        os.chdir(cwd)
    def spectrum(name):
        t,v=np.loadtxt(folder/name,comments="%",unpack=True)
        return np.exp(-2j*np.pi*np.outer(f,t))@v
    transfer=spectrum("voltage1")/spectrum("voltage0")
    exact=np.exp(-2j*np.pi*f*length*.001*np.sqrt(spec["er"])/299792458.)
    row=dict(step_mm=step,frequency_hz=f.tolist(),real=transfer.real.tolist(),imag=transfer.imag.tolist(),
             max_error=float(abs(transfer-exact).max()))
    (folder/"transfer.json").write_text(json.dumps(row,indent=2,allow_nan=False))
    print(step,row["max_error"])


if __name__=="__main__":
    for pitch in (.75,.375):
        run(pitch)
