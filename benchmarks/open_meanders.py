"""Antmicro gerber2ems open meanders. Compare raw complex reflection without fitting."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import re
import numpy as np
import shapely as sh
import skrf as rf
from emlab import cutout, report

REV = "61136c9299acc6f844f48b40b02c4dbb6ff01b14"


def outline(text):
    """Read the signal aperture on the two pinned KiCad Gerbers (mm, 4.6)."""
    if "%FSLAX46Y46*%" not in text or "%MOMM*%" not in text or "%ADD11C,0.185000*%" not in text:
        raise ValueError("Unexpected units or conductor aperture")
    paths=[]
    for line in text.split("\nD11*\n")[1].split("%TD")[0].splitlines():
        if not line.startswith("X"):
            continue
        match=re.fullmatch(r"X(-?\d+)Y(-?\d+)(?:I(-?\d+)J(-?\d+))?D0([12])\*",line)
        if not match:
            raise ValueError(line)
        end=complex(int(match[1]),int(match[2]))/1e6
        if match[5]=="1":
            pts=[pos,end]
            if match[3] is not None:
                center=pos+complex(int(match[3]),int(match[4]))/1e6
                theta=np.angle((end-center)/(pos-center))%(2*np.pi)
                if theta>np.pi+.01:
                    raise ValueError("Unexpected arc")
                pts=center+(pos-center)*np.exp(1j*np.linspace(0,theta,17))
                pts[-1]=end
            paths.append(sh.LineString([(-v.imag,v.real) for v in pts]))
        pos=end
    path=sh.union_all([p.buffer(.0925) for p in paths])
    if path.geom_type!="Polygon" or path.interiors:
        raise ValueError("Check open trace continuity")
    return path,sum(p.length for p in paths)


def prepare(src,out,*,launch=False):
    fab=src/"fab"
    top,=fab.glob("*F_Cu.gbr")
    copper,length=outline(top.read_text())
    ply=json.loads((fab/"stackup.json").read_text())["layers"][4]
    h,er,loss=(ply[k] for k in ("thickness","epsilon","lossTangent"))
    x0,y0,x1,y1=copper.bounds
    x0+=.0925
    center=(y0+y1)/2
    if launch:
        # J21/J22 pad 1 on Antmicro's full board, translated to the slice
        # centerline. The open fixture has no model for the connector itself.
        copper=copper.union(sh.box(x0-4.191/2,center-2.29/2,x0+4.191/2,center+2.29/2))
        x0=round(x0-4.191/2,6)
    y0,y1=center-2.3,center+2.3
    x1+=.8
    pts=" ".join(f"(xy {x:.6f} {y:.6f})" for x,y in list(copper.exterior.coords)[:-1])
    board=out/("launch.kicad_pcb" if launch else "open.kicad_pcb")
    board.write_text(f'''(kicad_pcb (layers (0 "F.Cu" signal) (31 "B.Cu" signal))
    (setup (stackup (layer "F.Cu" (type "copper") (thickness 0.035))
    (layer "dielectric 1" (type "core") (thickness {h}) (epsilon_r {er}) (loss_tangent {loss}))
    (layer "B.Cu" (type "copper") (thickness 0.035))))
    (net 1 "Trace") (net 2 "GND")
    (zone (net 1) (layer "F.Cu") (filled_polygon (layer "F.Cu") (pts {pts})))
    (zone (net 2) (layer "B.Cu") (filled_polygon (layer "B.Cu")
    (pts (xy {x0} {y0})(xy {x1} {y0})(xy {x1} {y1})(xy {x0} {y1})))))''')
    return dict(board=str(board),nets=["Trace"],reference_net="GND",
                bounds_mm=[x0,y0,x1,y1],near_layers=["F.Cu","B.Cu"],
                air_mm=.55,air_cells=4,cells_per_ply=3,mesh_mm=.55,curve_tolerance_mm=.012,
                port_mode="quasi_tem",local_port_mesh=True,port_refinements=4,
                large_mesh=True,max_free_edges=160000,max_tetrahedra=150000),length

HASHES={
    "tight":"1d464228c485b5a11ca156f65f3c2f0ee4f2d15f18d712f6b4482ce0665dcb2c",
    "loose":"2107e839eb54fcfb707cfeb06e9790ec591c0dd9e115fdf1725914bc4f1e5506",
}


def metrics(model, measured):
    return dict(mean_complex_error=float(abs(model-measured).mean()),
                mean_phase_error_deg=float(abs(np.angle(model*measured.conj(),deg=True)).mean()),
                mean_magnitude_error_dB=float(abs(20*np.log10(abs(model)/abs(measured))).mean()))


def run(root,folder,backend,reuse=False):
    summary=dict(revision=REV,reference_ohm=50,
                 scope="Published VNA data vs open-ended 3D trace. No fit, time shift or clipping.",
                 warnings=["VNA reference plane unconfirmed. Simulated feed at trace start. Pad variants include nominal SMA land only. Connector body excluded.",
                           "Ideal continuous return sheet, bare PEC trace, no mask, ground stitches or lower stack.",
                           "Measured magnitude exceeds unity at some samples. Interpret as a diagnostic only."])
    charts=[]
    for key in HASHES:
        name="meander_"+key
        src=root/"examples"/name
        out=folder/name
        out.mkdir(exist_ok=True,parents=True)
        files=[src/"vna.csv",src/"fab/stackup.json",*sorted((src/"fab").glob("*F_Cu.gbr"))]
        digest=hashlib.sha256(b"".join(a.read_bytes().replace(b"\r\n",b"\n") for a in files)).hexdigest()
        if digest!=HASHES[key]:
            raise ValueError(f"Expected the original Gerber, stack and VNA files from {REV}.")
        spec,length=prepare(src,out)
        data=np.loadtxt(files[0],delimiter=",",skiprows=1)[::32]
        data=data[(data[:,0]>=500)&(data[:,0]<=4000)]
        f=data[:,0]*1e6
        measured=data[:,1]+1j*data[:,2]
        z=data[:,3]+1j*data[:,4]
        np.testing.assert_allclose(measured,(z-50)/(z+50),atol=3e-5)
        models={"VNA":measured}
        stats=dict(length_mm=length,points=len(f),measured_above_unity=int(sum(abs(measured)>1)))
        for mesh,options in (("coarse",{}),("fine",dict(air_cells=7,cells_per_ply=4,mesh_mm=.44)),
                             ("pad",{}),("pad_fine",dict(air_cells=7,cells_per_ply=4,mesh_mm=.44))):
            if mesh=="pad":
                spec,_=prepare(src,out,launch=True)
            settings=dict(spec,backend=backend,frequency_hz=f.tolist(),**options)
            cache=out/(mesh+".json")
            board_hash=hashlib.sha256(Path(settings["board"]).read_bytes()).hexdigest()
            saved=json.loads(cache.read_text()) if reuse and cache.exists() else {}
            if saved.get("settings")==settings and saved.get("board_sha256")==board_hash:
                result=saved["solution"]
            else:
                result=cutout.solve(settings,open_end=True)
            s=np.ravel(np.array(result["s_real"])+1j*np.array(result["s_imag"]))
            models[mesh]=s
            stats[mesh]=dict(**metrics(s,measured),edges=result["mesh"]["free_edges"],
                             residual=result["max_relative_residual"],acceleration=result["acceleration"])
            rf.Network(f=f,f_unit="hz",s=s,z0=50).write_touchstone(str(out/mesh),form="ri")
            (out/(mesh+".json")).write_text(json.dumps(dict(settings=settings,board_sha256=board_hash,solution=result)))
        stats["mesh_change"]=metrics(models["fine"],models["coarse"])
        stats["pad_mesh_change"]=metrics(models["pad_fine"],models["pad"])
        summary[key]=stats
        with (out/"comparison.csv").open("w",newline="") as fh:
            w=csv.writer(fh)
            w.writerow(["frequency_Hz",*[k+"_"+v for k in models for v in ("real","imag")]])
            w.writerows(zip(f,*(a for s in models.values() for a in (s.real,s.imag))))
        for unit,fn in (("dB",lambda a:20*np.log10(abs(a))),("deg",lambda a:np.unwrap(np.angle(a))*180/np.pi)):
            charts.append(dict(name=key.title()+" meander · S11",x=f/1e9,xunit="GHz",yunit=unit,
                               lines={k:fn(a) for k,a in models.items()}))
    (folder/"summary.json").write_text(json.dumps(summary,indent=2))
    report.render(folder/"report.html","Open meanders · uncalibrated comparison",summary,charts)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path)
    parser.add_argument("--out",type=Path,default=Path("runs/meander_vna"))
    parser.add_argument("--backend",choices=["cpu","auto","cuda"],default="auto")
    parser.add_argument("--reuse",action="store_true",help="Reuse identical geometry and settings with the same solver version.")
    args=parser.parse_args()
    run(args.root,args.out,args.backend,args.reuse)
