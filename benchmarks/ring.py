"""Blind nominal-stack frequency check on a published FR-4 resonator."""
import csv
from hashlib import sha256
import json
from pathlib import Path
from urllib.request import urlopen
from zipfile import ZipFile

import numpy as np
import sexpdata
import skrf as rf
from scipy.signal import find_peaks

from emlab import mtrl, report, ring, ring_gap
from emlab.board import _get, _items, _value

PROJECT="daskals/Substrate-Permittivity-Extraction-Using-Ring-Resonator"
REV="487b3c79705e85d508b5cd9d95754eb3bea9f428"
BOARD="Ring_Resonator_with_solder_mask"
FILES={
    "Resonator_Design/"+BOARD+".kicad_pcb":"e7e8c57cda6706fc97d1de3fa53cc4f2cf522e764d680f50b745f3f3f0328223",
    "Resonator_Design/jlcpcb/production_files/GERBER-"+BOARD+".zip":"6da113bcc83fc3175d42246532b581eabb48233e3e13a8aeae7a2fad13290dd8",
    "Measurements/10M_6G_no_soldermask.s2p":"1ecb34412266535135ee88d82971f7e322dcd81fa78d6d37941901179084226e",
    "Measurements/10M_6G_soldermask.s2p":"db1722661f2ae326839c0140ee0602c923359c5d0962f13e4b2d7713f4737a1b",
}


def fetch(root):
    for name,digest in FILES.items():
        p=root/Path(name).name
        if p.exists():
            data=p.read_bytes()
        else:
            with urlopen(f"https://raw.githubusercontent.com/{PROJECT}/{REV}/{name}",timeout=30) as stream:
                data=stream.read(500000)
        if sha256(data).hexdigest()!=digest:
            raise ValueError("Checksum mismatch for "+name)
        if not p.exists():
            with p.open("xb") as stream:
                stream.write(data)


def geometry(root):
    board=sexpdata.loads((root/(BOARD+".kicad_pcb")).read_text(encoding="utf8"))
    stack={row[1]:row for row in _items(_get(_get(board,"setup"),"stackup"),"layer")}
    trace,=[row for row in _items(board,"gr_circle") if _value(row,"layer")=="F.Cu"]
    radius=np.linalg.norm(np.subtract(_get(trace,"end")[1:],_get(trace,"center")[1:]))
    width=_value(trace,"width")
    with ZipFile(root/("GERBER-"+BOARD+".zip")) as z:
        top=z.read(BOARD+"-CuTop.gbr").decode("ascii").replace("\r","")
    # Fixture-specific cross-check of the full-circle interpolation and aperture.
    units=round(radius*1e6)
    if not all(mark in top for mark in ("%FSLAX46Y46*%","%MOMM*%",f"%ADD11C,{width:.6f}*%",
                                         f"D11*\nX{units}Y0D02*",f"X{units}Y0I-{units}J0D01*")):
        raise ValueError("Copper artwork does not match the expected ring.")
    rect,=[row for row in _items(board,"gr_rect") if _value(row,"layer")=="F.Cu"]
    x,y=_get(rect,"start")[1:]
    pen=_value(rect,"width")
    gap=x-_get(trace,"end")[1]-width/2-pen/2
    feed_width=_get(rect,"end")[2]-y+pen
    if "X17600000Y1500000D02*" not in top or "%ADD10C,0.200000*%" not in top:
        raise ValueError("Expected the original feed aperture and coordinates.")
    core=stack["dielectric 1"]
    return dict(gap_mm=round(gap,6),feed_width_mm=feed_width,radius_mm=float(radius),width_mm=width,height_mm=_value(core,"thickness"),
                foil_mm=_value(stack["F.Cu"],"thickness"),er=_value(core,"epsilon_r"),
                tan_delta=_value(core,"loss_tangent"),mask_mm=_value(stack["F.Mask"],"thickness"))


def peaks(f,db):
    idx=find_peaks(db,height=-40,prominence=5,distance=200)[0]
    if len(idx)!=3:
        raise ValueError("Expected three clean measured transmission peaks.")
    return f[idx]


def frequencies(result):
    return np.array([m["frequency_hz"] for m in result["modes"]])


def run(root):
    root.mkdir(exist_ok=True,parents=True)
    fetch(root)
    geom=geometry(root)
    base=dict(geom)
    mask=base.pop("mask_mm")
    loss=base.pop("tan_delta")
    gap=base.pop("gap_mm")
    feed_width=base.pop("feed_width_mm")
    # No peak values enter the solves or the mode ordering.
    studies=[ring.solve(**base,cells=n,sectors=24*n,padding=7.) for n in (4,8,12,16)]
    clearance=[ring.solve(**base,cells=8,sectors=192,padding=p) for p in (5.,8.)]
    bare=frequencies(studies[-1])
    coated={str(dk):frequencies(ring.solve(**base,cells=16,sectors=384,padding=7.,
                                          mask_mm=mask,mask_er=dk)) for dk in (3.,3.5,4.)}
    grid=np.linspace(1e8,6e9,601)
    gamma,zc,_=mtrl.line(dict(height_mm=base["height_mm"],thickness_mm=base["foil_mm"],
        er=base["er"],tan_delta=loss,cells_per_height=16,dispersion="kirschning"),base["width_mm"],grid)
    orders=np.arange(1,4)
    quasi=np.interp(orders,gamma.imag*base["radius_mm"]*1e-3,grid)
    caps=[ring_gap.capacitance(**base,gap_mm=gap,feed_width_mm=feed_width,level=i) for i in (1,2,3)]
    loaded=ring_gap.loaded(bare,np.interp(bare,grid,zc.real),caps[-1])
    samples={}
    curves={}
    for label,file in [("Bare","no_soldermask"),("Masked","soldermask")]:
        data=rf.Network(str(root/f"10M_6G_{file}.s2p"))
        f=data.f
        if curves and not np.array_equal(f,prior):
            raise ValueError("Expected matched measurement grids.")
        prior=f
        curves[label]=data.s_db[:,1,0]
        samples[label]=peaks(f,curves[label])
    measured=samples["Bare"]
    error=100*(bare/measured-1)
    loaded_error=100*(loaded/measured-1)
    masked_error=100*(coated["3.5"]/samples["Masked"]-1)
    result=dict(loaded_mean_abs_percent=float(abs(loaded_error).mean()),
                loaded_error_percent=loaded_error.tolist(),feed_capacitance_fF=[v*1e15 for v in caps],
                bare_mean_abs_percent=float(abs(error).mean()),bare_worst_percent=float(abs(error).max()),
                masked_scenario_mean_abs_percent=float(abs(masked_error).mean()),
                circumference_mm=float(2*np.pi*base["radius_mm"]),sample_pitch_MHz=float(np.median(np.diff(f))*1e-6),
                source=f"https://github.com/{PROJECT}/tree/{REV}",nominal_stack=geom,
                assumptions=["Bare variant assumes identical copper and core to the published masked artwork.",
                    "Periodic 3D PEC ring with magnetic outer walls. No feeds, launch loading, radiation, dielectric loss or copper roughness.",
                    "Loaded estimate adds two electrostatic feed capacitances to the bare modes. No connector or driven feed network.",
                    "Mask scenarios use planar fill. Its permittivity is unpublished. Measured S21 is shown only to locate peaks.",
                    "2D uses smooth copper and nominal loss. Neither calculation fits a measured peak."],
                bare_frequency_error_percent=error.tolist(),
                mesh_studies=studies,clearance_5h_8h=clearance,
                last_mesh_change_percent=(100*(bare/frequencies(studies[-2])-1)).tolist(),
                mask_sensitivity_MHz={k:(v/1e6).tolist() for k,v in coated.items()})
    freq_lines={"Measured bare":measured,"3D isolated":bare,"3D plus gap estimate":loaded,"2D isolated":quasi,
                "Measured masked":samples["Masked"],"3D mask Dk 3.5":coated["3.5"]}
    with (root/"comparison.csv").open("w",newline="") as stream:
        writer=csv.writer(stream)
        writer.writerow(["mode",*[k+" MHz" for k in freq_lines],"isolated error %","loaded error %","masked scenario error %"])
        writer.writerows(zip(orders,*(v/1e6 for v in freq_lines.values()),error,loaded_error,masked_error))
    charts=[dict(name="VNA transmission Â· measurements only",x=f/1e9,xunit="GHz",yunit="dB",lines=curves),
            dict(name="Resonance frequency",x=orders,xunit="mode",yunit="GHz",lines={k:v/1e9 for k,v in freq_lines.items()}),
            dict(name="Bare frequency error",x=orders,xunit="mode",yunit="%",lines={"3D isolated":error,"3D plus gaps":loaded_error,"2D":100*(quasi/measured-1)}),
            dict(name="Mask-induced frequency change",x=orders,xunit="mode",yunit="MHz",
                 lines={"Measured":(samples["Masked"]-measured)/1e6,**{"Dk "+k:(v-bare)/1e6 for k,v in coated.items()}})]
    report.render(root/"report.html","Ring resonator Â· nominal geometry vs VNA",result,charts)
    (root/"summary.json").write_text(json.dumps(result,indent=2,allow_nan=False),encoding="utf8")
    return result


if __name__=="__main__":
    print(run(Path("runs/ring"))["bare_frequency_error_percent"])
