"""Headless four-layer openEMS screening model for the pinned Teray 10 GHz BPF."""
import json
import os
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import shapely as sh
import skrf as rf

from benchmarks import teray_filter as source


def geometry(root):
    _,registration=source.prepare(root)
    vias=np.loadtxt(root/"drills.csv",delimiter=",",skiprows=1)
    original=source.drills(root/"10GHz_BPF.PcbDoc")
    shift=vias[0,:2]-original[0,:2]
    mounts=source.mounting_pads(root/"10GHz_BPF.PcbDoc")
    mounts[:,:2]+=shift
    with ZipFile(root/"GERBER_10GHz_BPF.zip") as z:
        def layer(name):
            return source.artwork(z.read(next(p for p in z.namelist() if p.endswith("."+name))).decode())[0]
        top=layer("GTL")
        planes=[layer(ext) for ext in ("G1","G2","GBL")]
    if len(top)!=11 or any(len(p)!=1 or not p[0].equals(planes[0][0]) for p in planes):
        raise ValueError("Unexpected copper planes")
    rf_shapes=[top[i] for i in (0,1,2,3,4,5,7)]
    ground=sh.union_all([top[6],top[8]])
    if not sh.contains_xy(ground,*vias[:,:2].T).all():
        raise ValueError("Ground via outside pour")
    return rf_shapes,ground,planes[0][0],vias,mounts,registration


def grid(start,stop,lo,hi,pitch):
    core=np.linspace(lo,hi,int(np.ceil((hi-lo)/pitch))+1)
    left=np.linspace(start,lo,int(np.ceil((lo-start)/.16))+1)
    right=np.linspace(hi,stop,int(np.ceil((stop-hi)/.16))+1)
    edge=np.cumsum([.2,.25,.32,.42,.54,.7,.9,1.15])
    return np.r_[start-edge[::-1],left[:-1],core,right[1:],stop+edge]


def run(root=Path("runs/teray"),pitch=.09,steps=16000,drive=0):
    if drive not in (0,1) or pitch not in (.09,.075) or type(steps)!=int or steps<1:
        raise ValueError("Use drive 0 or 1, pitch .09 or .075, and positive steps")
    from CSXCAD import ContinuousStructure
    from openEMS import openEMS
    rf_shapes,ground,plane,vias,mounts,registration=geometry(root)
    folder=(root/f"fdtd_{pitch}_{drive}").resolve()
    folder.mkdir(exist_ok=True,parents=True)
    measured=rf.Network(str(root/"10GBPF.s2p"))
    f=measured.f[(measured.f>=5e9)&(measured.f<=15e9)]
    fd=openEMS(NrTS=steps,EndCriteria=1e-5)
    fd.SetGaussExcite(10e9,6e9)
    fd.SetBoundaryCond(["MUR"]*6)
    csx=ContinuousStructure()
    fd.SetCSX(csx)
    mesh=csx.GetGrid()
    mesh.SetDeltaUnit(.001)
    x0,y0,x1,y1=plane.bounds
    x=grid(x0,x1,13,46,pitch)
    y=grid(y0,y1,1.5,6.1,pitch)
    air=np.cumsum([.145,.195,.26,.35,.47,.63,.84,1.12,1.5])
    layers=[0,-.254,-.457,-.66]
    z=np.r_[-.66-air[::-1],-.66,-.457,-.254,-.127,0,air]
    for axis,values in zip("xyz",(x,y,z)):
        mesh.AddLine(axis,values)
    for name,low,high,er,df in [("RF",-.254,0,3.66,.0037),("FR4",-.66,-.254,4.2,.02)]:
        csx.AddMaterial(name,epsilon=er,kappa=2*np.pi*10e9*8.8541878128e-12*er*df).AddBox(
            [4.94,-4.6,low],[54.1,12.11,high],priority=1)
    pec=csx.AddMetal("copper")
    for p in [*rf_shapes,*ground.geoms]:
        pec.AddPolygon(np.asarray(p.exterior.coords[:-1]).T,"z",0,priority=5)
    for level in layers[1:]:
        pec.AddBox([x0,y0,level],[x1,y1,level],priority=5)
    void=csx.AddMaterial("bores",epsilon=1.)
    for u,v,pad,bore in np.vstack((vias,mounts)):
        for level in layers:
            pec.AddCylinder([u,v,level-.005],[u,v,level+.005],pad/2,priority=6)
        pec.AddCylinder([u,v,-.66],[u,v,0],bore/2+.025,priority=7)
        if bore>1:
            void.AddCylinder([u,v,-.66],[u,v,0],bore/2,priority=8)
    ports=[]
    for i,(u,mid) in enumerate([(x0,5.6),(x1,2.)]):
        center=y[abs(y-mid).argmin()]
        ports.append(fd.AddLumpedPort(i+1,50.,[u,center,-.254],[u,center,0],"z",
                                       excite=int(i==drive),priority=10))
    meta=dict(drive=drive,pitch=pitch,grid=[len(x),len(y),len(z)],steps=steps,
              registration=registration,ports_mm=[list(p.start) for p in ports])
    (folder/"model.json").write_text(json.dumps(meta,indent=2))
    print(meta,flush=True)
    cwd=Path.cwd()
    try:
        fd.Run(str(folder),verbose=0,numThreads=3)
    finally:
        os.chdir(cwd)
    for p in ports:
        p.CalcPort(str(folder),f)
    response=np.column_stack([p.uf_ref/ports[drive].uf_inc for p in ports])
    if not np.isfinite(response).all():
        raise ValueError("Invalid wave data")
    np.savez(folder/"response.npz",f=f,s=response)
    peak=abs(response[:,1-drive]).argmax()
    print(f[peak],20*np.log10(abs(response[peak,1-drive])))


if __name__=="__main__":
    run()
    run(drive=1)
    run(pitch=.075,steps=48000)
    from benchmarks.history import refresh
    refresh()
