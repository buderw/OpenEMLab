"""Check two additional four-layer filters against their independent VNA sweeps."""
from pathlib import Path
import json
import re
from zipfile import ZipFile

import numpy as np
import sexpdata as sx
import shapely as sh
import skrf as rf

from benchmarks import teray_filter as source,teray_vna
from emlab import cutout, report
from emlab.boardedit import _blank,_row


def build(root,label,layout,archive):
    doc=root/(layout+".PcbDoc")
    vias=source.drills(doc,expected=36)
    mounts=source.mounting_pads(doc)
    with ZipFile(root/("GERBER_"+archive+".zip")) as z:
        for ext in ("GTL","G1","G2","GBL"):
            text=z.read(next(n for n in z.namelist() if n.endswith("."+ext))).decode()
            shapes,pads=source.artwork(text,via_tool=13)
            shift,_=source.register(vias,pads)
            if ext=="GTL":
                if len(shapes)!=5:
                    raise ValueError("Unexpected top layer")
                copper=shapes
                offset=shift
            else:
                if not np.allclose(shift,offset,atol=.0001) or shapes:
                    raise ValueError("Unexpected plane")
                w,h=map(float,re.search(r"%ADD14R,([\d.]+)X([\d.]+)",text).groups())
                x,y=[int(t)*.0001 for t in re.search(r"D14\*\s*X(\d+)Y(\d+)D02",text).groups()]
                p=sh.box(x-w/2,y-h/2,x+w/2,y+h/2)
                if ext=="G1":
                    plane=p
                elif not plane.equals(p):
                    raise ValueError("Inconsistent ground layers")
    all_holes=np.vstack((vias,mounts))
    all_holes[:,:2]+=offset
    xmin,ymin,xmax,ymax=plane.bounds
    def local(x,y):
        return round(x-xmin,6),round(ymax-y,6)
    board=_blank(dict(size_mm=[round(xmax-xmin,6),round(ymax-ymin,6)],
                      foil_mm=[.035]*4,nets=["RF","GND"],
                      dielectrics=[dict(thickness_mm=.254,er=3.66,tan_delta=.0037),
                                   dict(thickness_mm=.203,er=4.2,tan_delta=.02),
                                   dict(thickness_mm=.203,er=4.2,tan_delta=.02)]))
    def zone(layer,p,index):
        pts=_row("pts",*[_row("xy",*local(x,y)) for x,y in list(p.exterior.coords)[:-1]])
        board.append(_row("zone",_row("net",index),_row("net_name","RF" if index==1 else "GND"),
                          _row("layer",layer),_row("polygon",pts),_row("filled_polygon",_row("layer",layer),pts)))
    for i,polygon in enumerate(copper):
        zone("F.Cu",polygon,1 if i==2 else 2)
    for layer in ("In1.Cu","In2.Cu","B.Cu"):
        zone(layer,plane,2)
    for x,y,pad,hole in all_holes:
        board.append(_row("via",_row("at",*local(x,y)),_row("size",round(pad,5)),
                          _row("drill",round(hole,5)),_row("layers","F.Cu","B.Cu"),_row("net",2)))
    boardfile=root/(label+".kicad_pcb")
    boardfile.write_text(sx.dumps(board))
    low,_,high,_=copper[2].bounds
    return dict(board=str(boardfile),bounds_mm=[round(low-xmin+.01,6),0,round(high-xmin-.01,6),round(ymax-ymin,6)],
                nets=["RF"],reference_net="GND",mesh_mm=.96,air_mm=1.5,cells_per_ply=1,curve_tolerance_mm=.027,
                port_mode="single",near_layers=["F.Cu","In1.Cu"],far_layers=["F.Cu","In1.Cu"],
                sidewalls="radiation",large_mesh=True,max_tetrahedra=120000,max_free_edges=120000)


def run(root=Path("runs/teray")):
    teray_vna.run(root)
    charts=[]
    summary=dict(scope="Assumed common stack and PEC. Board-edge feeds. Unverified connector planes and mesh convergence.")
    for label,layout,archive in teray_vna.CASES[1:]:
        spec=build(root,label,layout,archive)
        vna=rf.Network(str(root/(label+".s2p")))
        indices=np.arange(70,1191,70)
        spec["frequency_hz"]=vna.f[indices].tolist()
        result=cutout.solve(spec,bus=True)
        s=np.array(result["s_real"])+1j*np.array(result["s_imag"])
        sim=rf.Network(f=vna.f[indices],s=s,z0=50)
        sim.write_touchstone(str(root/(label+"_native.s2p")),form="ri")
        result["inputs"]=spec
        (root/(label+"_native.json")).write_text(json.dumps(result,indent=2))
        alternate=dict(spec,port_mode="quasi_tem")
        trial=cutout.solve(alternate,bus=True)
        alt=rf.Network(f=sim.f,s=np.array(trial["s_real"])+1j*np.array(trial["s_imag"]),z0=50)
        alt.write_touchstone(str(root/(label+"_quasi.s2p")),form="ri")
        trial["inputs"]=alternate
        (root/(label+"_quasi.json")).write_text(json.dumps(trial,indent=2))
        for j in (1,0):
            charts.append(dict(name=label+f" S{j+1}1",x=sim.f/1e9,xunit="GHz",yunit="dB",
                               lines={"Measured":vna.s_db[indices,j,0],"Single feed":sim.s_db[:,j,0],"Quasi-TEM":alt.s_db[:,j,0]}))
        mask=vna.s_db[indices,1,0]>=-3
        delta=abs(vna.s_db[indices,1,0]-sim.s_db[:,1,0])
        summary[label]=dict(passband_error_p95_dB=float(np.percentile(delta[mask],95)),
                            passband_samples=int(mask.sum()),tetrahedra=result["mesh"]["tetrahedra"],
                            barrels=len(result["via_geometry"]))
        summary[label]["quasi_tem_passband_error_p95_dB"]=float(np.percentile(
            abs(alt.s_db[mask,1,0]-vna.s_db[indices[mask],1,0]),95))
        summary[label]["max_port_change"]=float(np.max(abs(alt.s-sim.s)))
        summary[label]["measured_cutoff_GHz"]=float(vna.f[np.flatnonzero(vna.s_db[:,1,0]<-3)[0]]/1e9)
        print(label,summary[label],flush=True)
    report.render(root/"lowpass.html","Low-pass filters | measured and native",summary,charts)
    (root/"lowpass.json").write_text(json.dumps(summary,indent=2))


if __name__=="__main__":
    run()
    from benchmarks.history import refresh
    refresh()
