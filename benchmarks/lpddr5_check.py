"""Solve and compare the Antmicro windows prepared by lpddr5_window --all."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys

import numpy as np
import skrf as rf
from emlab import report


# Window folder, maximum planar edge, maximum dielectric step, air subdivisions.
CASES = {
    "joined3d": ("joined", .45, .11, 2),
    "j1": ("", .45, .11, 2),
    "mid3d": ("bridge", .45, .11, 2),
    "j2": ("second", .45, .11, 2),
    "b1": ("", .35, .08, 4),
    "bw": ("wide", .35, .08, 4),
    "bridge80": ("bridge", .35, .08, 4),
    "b2": ("second", .35, .08, 4),
    "step60": ("", .35, .06, 6),
    "bridge60": ("bridge", .35, .06, 6),
    "end60": ("second", .35, .06, 6),
    "step45": ("", .35, .045, 8),
    "step40": ("", .35, .04, 9),
}


def interface_cases():
    # Change edge resolution on both ends, preserving conductor geometry.
    common = dict(port_mode="quasi_tem",port_refinements=5,local_port_mesh=True,
                  edge_refinement_mm=[.0127,.0381])
    for prefix,pitch,span in (("strip",.45,.075),("check",.42,.10)):
        for key in ("step60","bridge60","end60"):
            yield prefix+key, CASES[key], dict(common,mesh_mm=pitch,port_strip_mm=span)
    control = dict(common,bisect_mesh=False,anchor_grid=True,reduce_to_reference_planes=True,
                   air_cells=12,cells_per_ply=5,mesh_mm=.21)
    yield "anchorline", CASES["bridge60"], control
    yield "shortanchor", CASES["bridge60"], dict(control,bounds_mm=[0,0,1.71,2])


def run(folder, backend, compare_only, interfaces=False):
    def execute(kind, key, spec):
        source = folder/(key+".json")
        source.write_text(json.dumps(spec, indent=2))
        subprocess.run([sys.executable, "-m", "emlab", kind, str(source),
                        "-o", str(folder/key)], check=True, stdout=subprocess.DEVNULL)

    def block(key):
        return dict(file=(folder/key/"channel.s4p").as_posix(), order=[1,2,3,4])

    jobs = [(name,settings,{}) for name,settings in CASES.items()]
    if interfaces:
        jobs.extend(interface_cases())
    for name,(window,pitch,dz,air),extra in jobs:
        case = json.loads((folder/window/"fine.json").read_text())
        case.update(mesh_mm=pitch, max_dielectric_step_mm=dz, air_cells=air,
                    bisect_mesh=True, backend=backend, max_free_edges=160000, max_tetrahedra=150000)
        case.update(extra)
        if compare_only:
            manifest=json.loads((folder/name/"manifest.json").read_text())
            for path in (folder/(name+".json"),Path(case["board"])):
                if hashlib.sha256(path.read_bytes()).hexdigest()!=manifest["input_hashes"].get(str(path)):
                    raise ValueError(f"Input changed since the {name} solve. Rerun the study.")
            prior=json.loads((folder/(name+".json")).read_text())
            prior.setdefault("port_mode","auto")
            case.setdefault("port_mode","auto")
            if prior != case:
                raise ValueError(f"Different settings for {name}. Rerun the study.")
        else:
            execute("cutout", name, case)

    # Straight region between the two actual port planes. Use sheet PEC for
    # the line as in the 3D windows, with the published outer prepreg.
    line = dict(name="RDQS0 F.Cu",pair=dict(kind="microstrip",length_mm=3.42,
                width_mm=.1016,gap_mm=.101602,height_mm=.11,er=4.29,tan_delta=.02,
                thickness_mm=0,rho_ohm_m=0,cells_per_height=24))
    for name,segments in {
        "matched":[block("j1"),line,block("j2")],
        "split":[block(k) for k in ("j1","mid3d","j2")],
        "split80":[block(k) for k in ("b1","bridge80","b2")],
        "split60":[block(k) for k in ("step60","bridge60","end60")],
    }.items():
        execute("cascade",name,dict(segments=segments))
    compare(folder)
    if interfaces:
        grid=json.loads((folder/"bridge"/"fine.json").read_text())["frequency_hz"]
        execute("cascade","line2d",dict(frequency_hz=grid,segments=[line]))
        half = dict(line,pair=dict(line["pair"],length_mm=1.71))
        execute("cascade","short2d",dict(frequency_hz=grid,segments=[half]))
        for prefix in ("","strip","check"):
            left,right = block(prefix+"step60"),block(prefix+"end60")
            for suffix,center in (("hybrid",line),("full",block(prefix+"bridge60")),
                                  ("control",block("anchorline"))):
                execute("cascade",prefix+suffix,dict(segments=[left,center,right]))
        compare(folder,interfaces=True)


def compare(folder,interfaces=False):
    charts = []
    summary = dict(scope="RDQS0 via-to-via section, 7.53 mm longitudinal span. Excludes package launch and connector.",
                   limits="Numerical cross-check only. Sheet PEC, no mask or roughness. Adjacent traces truncated. Mesh and port effects remain.")
    f = np.arange(6,17)*5e8
    transform = np.array([[1,-1,0,0],[0,0,1,-1]])/np.sqrt(2)
    groups = [
        ("Same mesh settings", {"joined3d":"One volume","split":"Three volumes","matched":"2D middle line"}),
        ("Three-volume refinement", {"split":"110 µm step","split80":"80 µm step","split60":"60 µm step"}),
        ("Window width", {"b1":"2.09 mm","bw":"3.30 mm"}),
        ("First transition", {"b1":"80 µm","step60":"60 µm","step45":"45 µm","step40":"40 µm"}),
    ]
    if interfaces:
        summary["comparison"]="Change only the middle section within each connected comparison. Control uses a separately refined straight 3D mesh."
        groups = [
            ("Straight 3.42 mm",{"line2d":"2D","anchorline":"3D control"}),
            ("Straight 1.71 mm",{"short2d":"2D","shortanchor":"3D control"}),
            ("Original connections",{"full":"All 3D","hybrid":"2D middle"}),
            ("Local strips 75 µm",{"stripfull":"All 3D","striphybrid":"2D middle","stripcontrol":"3D control middle"}),
            ("Local strips 100 µm",{"checkfull":"All 3D","checkhybrid":"2D middle","checkcontrol":"3D control middle"}),
            ("Hybrid mesh sensitivity",{"striphybrid":"75 µm","checkhybrid":"100 µm"}),
        ]
    for group, names in groups:
        matrices = {}
        for key,label in names.items():
            net = rf.Network(str(folder/key/"channel.s4p"))
            np.testing.assert_array_equal(net.f,f)
            np.testing.assert_allclose(net.z0,50)
            if not np.isfinite(net.s).all():
                raise ValueError(f"Nonfinite network in {key}")
            matrices[label] = transform @ net.s @ transform.T
        for row,metric in ((1,"SDD21"),(0,"SDD11")):
            lines = {k:20*np.log10(np.maximum(1e-15,abs(v[:,row,0]))) for k,v in matrices.items()}
            charts.append(dict(name=f"{group} · {metric}",x=f/1e9,xunit="GHz",yunit="dB",lines=lines))
            if interfaces and row==1:
                phase={k:np.rad2deg(np.unwrap(np.angle(v[:,row,0]))) for k,v in matrices.items()}
                charts.append(dict(name=f"{group} · transmission phase",x=f/1e9,xunit="GHz",yunit="deg",lines=phase))
            comparisons=list(zip(lines,list(lines)[1:]))
            if group=="Same mesh settings":
                comparisons.append(("One volume","2D middle line"))
            for a,b in comparisons:
                delta = abs(lines[a]-lines[b])
                summary[f"{group} · {a} vs {b} · {metric}"] = dict(
                    max_dB=float(delta.max()),at_GHz=float(f[delta.argmax()]/1e9),
                    max_phase_difference_deg=float(abs(np.angle(matrices[a][:,row,0]*
                        matrices[b][:,row,0].conj(),deg=True)).max()),
                    max_complex=float(abs(matrices[a][:,row,0]-matrices[b][:,row,0]).max()))
    stem="interfaces" if interfaces else "sensitivity"
    report.render(folder/(stem+".html"),"LPDDR5 RDQS0 · "+stem,summary,charts)
    (folder/(stem+".json")).write_text(json.dumps(summary,indent=2))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--folder",type=Path,default=Path("runs/lp5"))
    parser.add_argument("--backend",choices=["cpu","cuda","auto"],default="cuda")
    parser.add_argument("--reuse-cutouts",action="store_true")
    parser.add_argument("--interfaces",action="store_true",help="Include two port meshes and two straight controls.")
    args=parser.parse_args()
    run(args.folder,args.backend,args.reuse_cutouts,args.interfaces)
