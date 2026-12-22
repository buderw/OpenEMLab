"""Unfitted end-to-end hybrid benchmark using Tobias Ammann's AISLER fixture."""
from hashlib import sha256
import json
from pathlib import Path
from urllib.request import urlopen

import numpy as np
import skrf as rf

from benchmarks.vna_ports import compare
from emlab import bankio,mtrl

REV="19d701d566c2d2f8c60e4a5d2521bdf397da3b0a"
URL="https://raw.githubusercontent.com/toammann/Multilayer_SMA2Microstrip/"+REV+"/"
PROJECT="https://github.com/toammann/Multilayer_SMA2Microstrip/tree/"+REV
MODEL="openEMS_aisler_sma_v2/"
PCB="KiCAD_Rosenberger_32K242-40ML5_testboard_v2/rosenberger_32K242-40ML5_testboard_v2.kicad_pcb"
PARAM="FreeCAD_Aisler6LayerHD_SMA_v2/param.txt"
LAUNCH=MODEL+"rosenberger_32K242-40ML5_on_aisler_6layer_v2_final_2023-05-11_153429.s2p"
MEASURED=MODEL+"SMA_Rosenberger_32K242-40ML5v2_Aisler6LayerHD_meas.s2p"
PINS={
    PCB:"1ad18c9c7947be744089c67a881de777d1243046cf1b2cada5a9039a3f74dbb9",
    PARAM:"8bf42bddb0bba9d7e45e991677176b04aa4bec6b7b6cda31675bd254e9574309",
    LAUNCH:"93ff1de85dc6828a7ade85a54eef2d38b0842fa000e272684c837e5ca84f70be",
    MEASURED:"cff08db66b6ae69d0ea439c1d5484a2b7409a90679f3064872a8063fe1274381",
}


CONTROL="OPENEMS_microstripAisler6Lay/combLineTabbed6G_2xthru_deemb.s2p"
CONTROL_URL=("https://raw.githubusercontent.com/toammann/OpenEMS_MultiTermDebyeExperiments/"
             "a780d7b5ca3e4cbd612e9431409bc943a47c2e53/")
PINS[CONTROL]="edf36a85c24642290edc67ca0091c155d5b69bae9891ab06ec3945ee336cb711"


def fetch(root,name):
    p=root/Path(name).name
    if not p.exists():
        with urlopen((CONTROL_URL if name==CONTROL else URL)+name,timeout=30) as response:
            data=response.read(8_000_000)
        if sha256(data).hexdigest()!=PINS[name]:
            raise ValueError("Upstream file changed")
        with p.open("xb") as stream:
            stream.write(data)
    if sha256(p.read_bytes()).hexdigest()!=PINS[name]:
        raise ValueError(f"Unexpected input {p}")
    return p


def assemble(launch,line):
    """Both supplied launches have the coax at port one."""
    return bankio.cascade(bankio.cascade(launch,line,bus=True),launch[:,::-1,::-1],bus=True)


def predict(root,cells,*,dispersive=False,rails=False):
    pcb=fetch(root,PCB).read_text(encoding="utf8")
    params={line.split()[0]:float(line.split()[1]) for line in
            fetch(root,PARAM).read_text(encoding="utf8").splitlines() if line.strip()}
    if pcb.count("(via ")!=142 or '(width 0.65) (layer "F.Cu")' not in pcb:
        raise ValueError("Unexpected layout")
    # Port 2 of the supplied simulated launch is at the end of the compensation pad.
    length=48.6-2*sum(params[k] for k in ("slot_x","edge_spacing_copper_x",
                                            "l01_pad_x","l01_compL_x","l01_compC_x"))
    if not np.isclose(length,28.9):
        raise ValueError("Unexpected launch separation")
    launch=rf.Network(str(fetch(root,LAUNCH)))
    # Exact shared native points of the 18.75 MHz and 10 MHz sweeps through 20 GHz.
    f=np.arange(1,134)*150e6
    idx=np.searchsorted(launch.f,f)
    if not np.array_equal(launch.f[idx],f) or not np.all(launch.z0==50):
        raise ValueError("Unexpected simulated launch grid or reference")
    a=launch.s[idx]
    # In1 copper is cleared below this route. Assume resin fill in its place.
    h1=params["sub01_th"]+params["l02_th"]
    h2=params["sub02_th"]
    model=dict(height_mm=h1+h2,thickness_mm=params["l01_th"],
               below_layers=[dict(thickness_mm=h1,er=4.3,tan_delta=.013),
                             dict(thickness_mm=h2,er=4.6,tan_delta=.012)],
               er=4.45,tan_delta=.0125,reference_hz=6e9,dielectric_model="wideband",
               cells_per_height=cells,rho_ohm_m=1.724e-8)
    if dispersive:
        model["dispersion"]="complex_kirschning"
    if rails:
        model["ground_clearance_mm"]=round((params["l01_wg_trace_gndfree"]-params["l01_wg_trace_w"])/2,6)
    gamma,z,_=mtrl.line(model,params["l01_wg_trace_w"],f)
    r,t=mtrl.step(gamma,z/50,length*.001)
    line=np.stack([r,t,t,r],axis=1).reshape(-1,2,2)
    s=assemble(a,line)
    return f,s,dict(length_mm=length,width_mm=params["l01_wg_trace_w"],model=model)


def line_control(root,model,out=None):
    """23.5 mm is the difference used by the published geometry script."""
    path=fetch(root,CONTROL)
    f=rf.Network(str(path)).f
    if not np.allclose(f,np.arange(1,2001)*1e7,rtol=0,atol=.001):
        raise ValueError("Unexpected line sweep")
    below=[dict(layer) for layer in model["below_layers"]]
    below[0]["thickness_mm"]=.17126
    below[1]["tan_delta"]=.02
    model=dict(model,height_mm=.37126,below_layers=below)
    g,z,_=mtrl.line(model,.65,f)
    r,t=mtrl.step(g,z/50,.0235)
    s=np.stack([r,t,t,r],axis=1).reshape(-1,2,2)
    out=out or root
    sim=out/"line.s2p"
    rf.Network(f=f,f_unit="hz",s=s,z0=50).write_touchstone(str(sim.with_suffix("")),form="ri")
    spec=dict(simulation=str(sim),measurement=str(path),ports=[1,2],source=CONTROL_URL+CONTROL,
              input_hashes={CONTROL:PINS[CONTROL]},settings=model,length_mm=23.5,terms={f"S{i}{j}":dict(drive=j,receive=i,
              kind="reflection" if i==j else "through") for i in (1,2) for j in (1,2)},
              limitations=["De-embedded line control related to the launch fixture.",
                           "Uses 52.4 minus 28.9 mm from microstripAisler6Lay.m. The driver comment conflicts.",
                           "Smooth copper, no mask or discrete via fences.",
                           "Kirschning dispersion is approximate." if model.get("dispersion") else "Static cross section."])
    return compare(spec,out/"line_control")


def run(root=Path("runs/aisler")):
    root.mkdir(parents=True,exist_ok=True)
    f,coarse,_=predict(root,12)
    _,s,settings=predict(root,24)
    sim=root/"hybrid.s2p"
    rf.Network(f=f,f_unit="hz",s=s,z0=50).write_touchstone(str(sim.with_suffix("")),form="ri")
    spec=dict(simulation=str(sim),measurement=str(fetch(root,MEASURED)),ports=[1,2],
              source=PROJECT,settings=settings,
              input_hashes={k:v for k,v in PINS.items() if k!=CONTROL},
              mesh_peak_complex_change=float(abs(coarse-s).max()),
              limitations=["Published openEMS launch at both ends, reversed at the far end.",
                           "OpenEMLab isolated microstrip approximation. No coplanar returns, mask or roughness.",
                           "No measurement alignment, parameter fit or measured launch de-embedding."],
              terms={f"S{i}{j}":dict(drive=j,receive=i,kind="reflection" if i==j else "through")
                     for i in (1,2) for j in (1,2)})
    (root/"spec.json").write_text(json.dumps(spec,indent=2))
    line_control(root,settings["model"])
    return compare(spec,root)


def sensitivity(root=Path("runs/aisler")):
    """Keep the original unfitted prediction and vary only the field assumptions."""
    run(root)
    for rails in (False,True):
        folder=root/("dispersive_rails" if rails else "dispersive")
        folder.mkdir(exist_ok=True)
        f,s,settings=predict(root,24,dispersive=True,rails=rails)
        sim=folder/"hybrid.s2p"
        rf.Network(f=f,f_unit="hz",s=s,z0=50).write_touchstone(str(sim),form="ri")
        spec=json.loads((root/"spec.json").read_text())
        spec.pop("mesh_peak_complex_change")
        spec.update(settings=settings,simulation=str(sim))
        control=line_control(root,settings["model"],folder)
        limitations=["Smooth copper, no mask or discrete via fences.",
                     "Kirschning dispersion is an isolated microstrip approximation.",
                     "Continuously grounded rails." if rails else "No lateral grounds."]
        spec["limitations"]=spec["limitations"][:1]+limitations
        fixture=compare(spec,folder)
        for label,result in (("line",control),("fixture",fixture)):
            print(folder,label,[(r["metric"],round(r["value"],4)) for r in result["checks"]
                                if r["metric"].startswith("S21") and "peak" not in r["metric"]])


if __name__=="__main__":
    result=run()
    print(result["samples"],result["inputs"]["mesh_peak_complex_change"])
    for r in result["checks"]:
        print(r["metric"],r["value"])
    from benchmarks.history import refresh
    refresh()
