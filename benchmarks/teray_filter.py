"""Reduced 3D cutout of the seven coupled copper regions of the pinned 10 GHz BPF."""
import json
from pathlib import Path
import re
import struct
from zipfile import ZipFile

import numpy as np
import sexpdata as sx
import shapely as sh
import skrf as rf
from scipy.spatial import cKDTree

from emlab import cutout, report
from emlab.boardedit import _blank, _row
from benchmarks import teray_vna


def artwork(text,via_tool=17):
    """Read only region contours and via flashes on the pinned metric Gerbers."""
    if not all(t in text for t in ("%FSLAX44Y44*%","%MOMM*%",f"%ADD{via_tool}C,0.5080*%")):
        raise ValueError("Unexpected artwork units or aperture")
    x=y=tool=region=None
    polygons=[]
    flashes=[]
    for token in text.split("*"):
        t=token.strip("% \r\n\t")
        if t=="G36":
            region=[]
        elif t=="G37":
            poly=sh.Polygon(region)
            if not poly.is_valid:
                raise ValueError("Invalid region")
            polygons.append(poly)
            region=None
        elif re.fullmatch(r"D[1-9]\d+",t):
            tool=int(t[1:])
        elif m:=re.fullmatch(r"(?:X(-?\d+))?(?:Y(-?\d+))?D0([123])",t):
            if m[1]:
                x=int(m[1])/10000
            if m[2]:
                y=int(m[2])/10000
            if region is not None and (m[1] or m[2]):
                region.append((x,y))
            if tool==via_tool and m[3]=="3":
                flashes.append((x,y))
        elif region is not None and t:
            raise ValueError("Unsupported contour command")
    return polygons,np.array(flashes)


def drills(path,expected=304):
    import olefile
    with olefile.OleFileIO(str(path)) as pcb:
        raw=pcb.openstream("Vias6/Data").read()
        count=struct.unpack("<I",pcb.openstream("Vias6/Header").read(4))[0]
    if count!=expected or len(raw)!=326*count:
        raise ValueError("Unexpected Vias6 stream")
    rows=[]
    for i in range(0,len(raw),326):
        if struct.unpack_from("<BI",raw,i)!=(3,321):
            raise ValueError("Unexpected via record")
        x,y,pad,bore,start,end=struct.unpack_from("<iiIIBB",raw,i+18)
        if (pad,bore,start,end)!=(200000,120000,1,32):
            raise ValueError("Unexpected padstack")
        rows.append((x,y,pad,bore))
    return np.array(rows)*2.54e-6


def mounting_pads(path):
    """Read the four plated mounting holes in this project's pinned Altium files."""
    import olefile
    with olefile.OleFileIO(str(path)) as pcb:
        data=pcb.openstream("Pads6/Data").read()
        if len(data)!=4*236 or pcb.openstream("Components6/Header").read(4)!=bytes(4):
            raise ValueError("Unexpected Altium connector records")
    pads=np.array([struct.unpack_from("<9i",data,i+43) for i in range(0,len(data),236)])*2.54e-6
    if not np.allclose(pads[:,2:],[2.5]*6+[2.1],atol=.00001):
        raise ValueError("Unexpected mounting diameters")
    return pads[:,[0,1,2,8]]


def register(vias,flashes):
    if len(flashes)!=len(vias):
        raise ValueError("Via count mismatch")
    offset=flashes.mean(axis=0)-vias[:,:2].mean(axis=0)
    distances,idx=cKDTree(flashes).query(vias[:,:2]+offset)
    if len(set(idx))!=len(vias) or max(distances)>.0001:
        raise ValueError("Drill registration failed")
    return offset,float(max(distances))


def prepare(root):
    teray_vna.run(root)
    vias=drills(root/"10GHz_BPF.PcbDoc")
    errors={}
    with ZipFile(root/"GERBER_10GHz_BPF.zip") as z:
        for ext in ("GTL","G1","G2","GBL"):
            polys,pads=artwork(z.read(next(n for n in z.namelist() if n.endswith("."+ext))).decode())
            shift,errors[ext]=register(vias,pads)
            if ext=="GTL":
                offset=shift
                copper=[polys[i] for i in (0,1,2,3,4,5,7)]
            elif not np.allclose(shift,offset,atol=.0001,rtol=0):
                raise ValueError("Gerber origin mismatch")
    vias[:,:2]+=offset
    np.savetxt(root/"drills.csv",vias,delimiter=",",header="x_mm,y_mm,pad_mm,drill_mm",comments="")
    if len(sh.union_all(copper).geoms)!=7:
        raise ValueError("Unexpected resonator connectivity")
    board=_blank(dict(size_mm=[60,12],foil_mm=[.035,.035],
                      dielectrics=[dict(thickness_mm=.254,er=3.66,tan_delta=.0037)],nets=["RF","GND"]))
    for i,p in enumerate(copper+[sh.box(1,.1,59,11)]):
        layer="B.Cu" if i==7 else "F.Cu"
        pts=_row("pts",*[_row("xy",x,y) for x,y in list(p.exterior.coords)[:-1]])
        board.append(_row("zone",_row("net",2 if i==7 else 1),_row("net_name","GND" if i==7 else "RF"),
                          _row("layer",layer),_row("polygon",pts),_row("filled_polygon",_row("layer",layer),pts)))
    path=root/"resonators.kicad_pcb"
    path.write_text(sx.dumps(board))
    return path,errors


def run(root=Path("runs/teray"),pitch=.95):
    path,errors=prepare(root)
    measured=rf.Network(str(root/"10GBPF.s2p"))
    idx=np.arange(1013,1214,50)
    spec=dict(board=str(path),nets=["RF"],reference_net="GND",dc_isolated_ports=True,
              bounds_mm=[11.,.6,48.,7.],air_mm=1.2,mesh_mm=pitch,cells_per_ply=1,
              near_layers=["F.Cu","B.Cu"],far_layers=["F.Cu","B.Cu"],sidewalls="radiation",
              frequency_hz=measured.f[idx].tolist(),port_mode="quasi_tem")
    result=cutout.solve(spec,bus=True)
    s=np.array(result["s_real"])+1j*np.array(result["s_imag"])
    sim=rf.Network(f=measured.f[idx],s=s,z0=50)
    folder=root/f"screen_{pitch}"
    folder.mkdir(exist_ok=True)
    sim.write_touchstone(str(folder/"resonators"),form="ri")
    result.update(inputs=spec,registration_error_mm=errors,
                  warnings=result["warnings"]+["Reduced resonator screen only. Solid first ground, nominal substrate, no launches, side grounds or vias. Different planes from VNA."])
    (folder/"summary.json").write_text(json.dumps(result,indent=2))
    print(errors,result["mesh"]["tetrahedra"],result["max_relative_residual"])
    print(sim.f/1e9,sim.s_db[:,1,0])
    return result


def study(root=Path("runs/teray")):
    responses={}
    summary={"scope":"Reduced PEC filter. Excludes launches, ground fences and side grounds. No VNA correlation score."}
    for pitch in (.95,.75):
        row=run(root,pitch)
        responses[str(pitch)+" mm"]=np.array(row["s_real"])+1j*np.array(row["s_imag"])
        summary[str(pitch)+" mm"]=row["mesh"]["tetrahedra"]
    a,b=responses.values()
    summary["max_complex_change"]=float(np.max(abs(a-b)))
    charts=[dict(name=name,x=np.array(row["frequency_hz"])/1e9,xunit="GHz",yunit="dB",
                 lines={k:20*np.log10(abs(s[:,i,0])) for k,s in responses.items()})
            for i,name in enumerate(["S11 reflection","S21 transmission"])]
    report.render(root/"mesh.html","TerayTech resonators | mesh sensitivity",summary,charts)
    return summary


if __name__=="__main__":
    print(study())
    from benchmarks.history import refresh
    refresh()
