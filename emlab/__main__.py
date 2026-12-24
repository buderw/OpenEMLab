"""OpenEMLab command line."""
import os
for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[key] = "1"
import argparse
import csv
import hashlib
import json
from pathlib import Path
from importlib import import_module, metadata
import sys
from datetime import datetime, timezone
from time import perf_counter
import numpy as np
from . import report, __version__


def save(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False,
                               default=lambda x:x.tolist())+"\n",encoding="utf-8")


def run(args):
    source = Path(args.input)
    out = Path(args.out)
    out.mkdir(exist_ok=True,parents=True)
    kind = args.study
    spec = {} if kind=="network" else json.loads(source.read_text(encoding="utf-8-sig"))
    if not isinstance(spec,dict):
        raise ValueError("Study must be a JSON object.")
    def dependencies(obj):
        if isinstance(obj,dict):
            for k,v in obj.items():
                if k in ("board","file","pair_file") and isinstance(v,str):
                    yield Path(v)
                else:
                    yield from dependencies(v)
        elif isinstance(obj,list):
            for item in obj:
                if isinstance(item,(list,dict)):
                    yield from dependencies(item)
    inputs=set([source,*dependencies(spec)])
    if getattr(args,"mask",None):
        inputs.add(Path(args.mask))
    names=("convergence.csv","correlation.csv","thermal_block.json","package.pkg","design.kicad_pcb","trajectories.vtu","impulse.csv","prism.vtu","surface.vtu","filter.kicad_pcb","filter.s2p","impedance.json","channel.s2p","windows.csv","rom.json","rom.mat","assembly.vtu","fabrication.kicad_dru","sidebands.csv","planar.geojson","rails.json","checks.csv","events.jsonl","pattern.csv","edited.kicad_pcb","buildup.kicad_pcb","review.sqlite","review.docx","review.csv","selected.json","solver.jsonl","connections.svg","flow.vtu","modes.vtu","die.cir","driven.cir","assembly.cir","progress.html","progress.json","thermal_terminals.csv","components.csv","temperatures.html","laminate.html","laminate.vtu","import_report.html","connectivity.json","import_summary.json","report.pdf","ports.csv","channel.s32p","crosstalk.csv",*(f"lane{i}.s4p" for i in range(1,9)),"model.json","section.json","fields.json","summary.json","eyes.json","timing.json",
           "tdr.json","manifest.json","report.html","channel.s4p","channel.ts","guide.s2p","sweep.csv","solid.vtu","field.vtu","matrices.csv","thermal.csv","comparison.csv","populations.csv","cases.csv","violations.csv","rails.cir","tree.svg","stackup.csv","plane.vtu","findings.csv","transient.csv","circuit.cir","fields.csv","variants.csv","imported.kicad_pcb","via_inventory.json","memory.csv","paths.csv","model.cir","state.json","heatnet.json","interconnects.csv","active.cir","passive.cir","matching.cir","switched.cir","digital.json")
    if kind=="osfp":
        lanes=spec.get("lanes",8)
        if type(lanes)!=int or not 1<=lanes<=1024:
            raise ValueError("Specify 1 to 1024 differential lanes.")
        names+=(f"uncoupled.s{4*lanes}p","plane_impact.csv","internal_plane.json",f"channel.s{4*lanes}p",f"differential.s{2*lanes}p",*(f"lane{i+1}.s4p" for i in range(lanes)))
    if kind=="bus":
        from .bus import conductors
        names+=(f"bus.s{2*len(conductors(spec))}p",)
    targets={(out/name).resolve() for name in names}
    if any(p.resolve() in targets for p in inputs):
        raise ValueError("Choose a separate output folder to preserve inputs.")
    hashes={str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs}
    level=getattr(args,"log_level","info")
    match=getattr(args,"log_contains","").casefold()
    started=perf_counter()
    with (out/"events.jsonl").open("w",encoding="utf8") as stream:
        def event(severity,message):
            if ("info","warning","error").index(severity)<("info","warning","error").index(level):
                return
            if match not in message.casefold():
                return
            entry=dict(utc=datetime.now(timezone.utc).isoformat(),study=kind,level=severity,
                       elapsed_s=perf_counter()-started,message=message)
            stream.write(json.dumps(entry)+"\n")
            stream.flush()
        event("info","Study started")
        try:
            _execute(args,source,out,kind,spec,hashes,event)
        except Exception as exc:
            event("error",f"{type(exc).__name__} {exc}")
            raise
        event("info","Study completed")


def _execute(args,source,out,kind,spec,hashes,event):
    imported = None
    if kind in ("layout","board","solid","route","autopair","cutout","audit","rules") and isinstance(spec.get("board"),dict):
        source_board = spec["board"].copy()
        format_name = source_board.pop("format", None)
        if format_name not in ("ipc","odb","gerber"):
            raise ValueError("Use ipc, gerber or odb as the board format.")
        overrides=set(spec) & {"via_padstacks", "thickness_mm_by_layer", "z_mm_by_layer"}
        if kind in ("cutout","autopair") and format_name in ("ipc","gerber"):
            overrides.discard("via_padstacks")
        if overrides:
            raise ValueError("Use the imported stack and padstacks for a one-step board study.")
        imported = import_module("emlab."+format_name).solve(source_board,out)
        save(out/"import_summary.json", imported)
        (out/"report.html").replace(out/"import_report.html")
        spec["board"] = str(out/"imported.kicad_pcb")
        if "backdrill_files" in spec:
            from .excellon import backdrills
            if kind not in ("cutout","autopair") or format_name not in ("gerber","ipc"):
                raise ValueError("Use imported IPC or Gerber cutouts for backdrill_files.")
            inventory=json.loads((out/"via_inventory.json").read_text(encoding="utf8"))
            spec["via_padstacks"]=backdrills(inventory,spec.pop("backdrill_files"),spec.get("via_padstacks"))
    elif "backdrill_files" in spec:
        raise ValueError("Backdrill files require an IPC or Gerber source.")
    if kind in ("dc","board"):
        if args.fields or getattr(args,"pdf",False):
            spec["fields"]=True
        result = import_module("emlab."+kind).solve(spec)
        if "fields" in result:
            from .dc_view import render
            render(result,out/"report.html")
            save(out/"fields.json",result.pop("fields"))
    elif kind=="timing":
        from .timing import evaluate
        result,eyes = evaluate(spec)
        result["assumptions"] = spec
        result["model"] = "Linear resistively terminated paths, periodic NRZ, normalized levels. Exploratory only."
        save(out/"eyes.json",eyes)
        report.timing(out/"report.html",result,eyes)
    elif kind=="solid":
        from . import solid, solid_view
        if "thermal" in spec and spec.get("mesh_only"):
            raise ValueError("Heat transfer requires an electrical solve.")
        result=solid.solve(spec,out)
        solid_view.render(result,out)
    elif kind in ("wave","workflow","charging","rfscene","assembly3d","jobqueue","pdnedit","rom","electromotor","scatter","foil","package3d","powerfault","bus","flex","heatcontrol","planarfilter","ami","prism","mcad","codesign","touchcell","particle","linkmargin","thermalblock","ibispkg","planarwave","pads","defgrid","multipole","correlation","portstudy","wavecell","cosim","fabcheck","harmonic","busbar","magnetics","cadbridge","powerchain","fieldwire","boardedit","buildup","vibration","thermobow","rfarray","cable","optimize","review","escalate","duct","cavity","statistical","interposer","pdn","airflow","diegrid","gerber","burst","serial","powergrid","enclosure","warpage","weave","memorycheck","scope","audit","compare","rules","heatnet","rails","experiment","schematic","planes","circuit","campaign","fdtd","reliability","ipc","ibis","cooling","memory","macromodel","receiver","rfheat","poweraware","package","filters","mission","osfp","layout","allegro","odb","mtrl","twoline"):
        result = import_module("emlab."+kind).solve(spec,out)
    else:
        from . import network
        if kind=="network":
            f,s,z0,info = network.read_info(source,args.order,args.z0)
            details = {"input_order":info["order"], "touchstone":info}
        else:
            if kind=="route":
                from .routes import extract
                spec = extract(spec)
                save(out/"section.json",spec)
            model = import_module("emlab."+("pair" if kind=="route" else kind))
            if kind in ("route","pair"):
                spec.setdefault("include_fields",True)
            details = model.solve(spec,out) if kind=="cutout" else model.solve(spec)
            if kind=="route":
                details["route_metadata"]=spec.get("route_metadata",{})
            f = np.asarray(details.pop("frequency_hz"))
            s = np.asarray(details.pop("s_real"))+1j*np.asarray(details.pop("s_imag"))
            z0 = details.pop("z0_ohm")
            save(out/"model.json",details)
        mask=spec.get("loss_mask")
        if getattr(args,"mask",None):
            mask=json.loads(Path(args.mask).read_text(encoding="utf-8-sig"))
        result,traces,mixed = network.analyze(f,s,z0,args.rate,args.max_il,args.min_rl,mask)
        if "synthesis" in details:
            result["synthesis"]=details["synthesis"]
            result["synthesized_width_mm"]=details["synthesis"]["width_mm"]
            spec=dict(spec,width_mm=result["synthesized_width_mm"])
            spec.pop("synthesize",None)
        baseline=None
        if "materials" in details:
            from .materials import export_stack
            result["materials"]=details["materials"]
            findings=export_stack(out/"stackup.csv",details["materials"],spec)
            if "fabrication_limits" in spec:
                result["fabrication_violations"]=findings
                result["warnings"].extend(findings)
            if "modes" in details:
                result["participation"]={k:v["layer_participation"] for k,v in details["modes"].items()}
            if "conductor_model" in details:
                result["conductor_model"]=details["conductor_model"]
                result["mesh"]=details["mesh"]
            if details["materials"].get("face_roughness") or any(details["materials"][k]["model"]!="smooth" for k in ("trace_roughness","plane_roughness")):
                ref=model.solve(dict(spec,trace_roughness={"model":"smooth"},
                                     plane_roughness={"model":"smooth"},face_roughness={},include_fields=False))
                baseline=np.asarray(ref["s_real"])+1j*np.asarray(ref["s_imag"])
        if "power_fractions" in details:
            result["max_energy_error"]=details["max_energy_error"]
            for part in details["power_fractions"][0]:
                traces["absorbed_"+part]=np.array([row[part] for row in details["power_fractions"]])
        if "smooth_real" in details:
            baseline=np.asarray(details["smooth_real"])+1j*np.asarray(details["smooth_imag"])
            for key in ("loss_fractions","conductor_model","rho_ohm_m","roughness"):
                result[key]=details[key]
            for group in details["loss_fractions"][0]:
                traces[group+"_loss_fraction"]=np.array([row[group] for row in details["loss_fractions"]])
        if baseline is not None:
            control,curves,_=network.analyze(f,baseline,z0,args.rate)
            for key in ("insertion_loss_dB","return_loss_near_dB","return_loss_far_dB","group_delay_ps"):
                traces["smooth_"+key]=curves[key]
                traces["delta_"+key]=traces[key]-curves[key]
            if "nyquist" in result:
                result["smooth_nyquist"]=control["nyquist"]
                result["extra_il_at_nyquist_dB"]=result["nyquist"]["insertion_loss_dB"]-control["nyquist"]["insertion_loss_dB"]
        if mask is not None:
            result["loss_mask"]=mask
        extra=[]
        if args.tdr_ps is not None:
            from . import tdr
            result["tdr"],extra = tdr.solve(f,mixed,z0,args.tdr_ps)
            save(out/"tdr.json",extra)
        if "conditioning" in details:
            params=dict(details["conditioning"])
            if "impulse_check" in params:
                check=dict(params["impulse_check"])
                extra.append(dict(name="Windowed impulse at worst negative-energy port pair",
                                  x=check.pop("time_ps"),xunit="ps",yunit="wave",
                                  lines={"impulse":check.pop("impulse")}))
                params["impulse_check"]=check
            result["conditioning"]=params
        if kind=="autopair":
            result["route_plan"]=details["route_plan"]
            for index,section in enumerate(result["route_plan"]["sections"],1):
                audit=section.get("line_audit")
                if audit:
                    extra.append(dict(name=f"Section {index} uniform line versus Maxwell",
                                      x=f/1e9,xunit="GHz",yunit="absolute complex error",
                                      lines={key:audit[key] for key in ("reflection","transmission","conversion")}))
                study=section.get("via_convergence")
                if not study:
                    continue
                history=study["history"][1:]
                ratios={key:[row["change"][key]/limit for row in history]
                        for key,limit in study["limits"].items()}
                ratios["Limit"]=[1.]*len(history)
                extra.append(dict(name=f"Section {index} via refinement relative to limits",
                                  x=[row["free_edges"] for row in history],xunit="edges",yunit="ratio",
                                  lines=ratios))
        if kind=="route":
            result["route"]=details["route_metadata"]
        if kind=="cutout":
            for port in details["ports"]:
                if "wave_modes" not in port:
                    continue
                modes=port["wave_modes"]
                axis=np.asarray([m["frequency_hz"] for m in modes])/1e9
                end=port["end"].capitalize()
                if len({len(m["effective_indices"]) for m in modes})==1:
                    lines={f"Index rank {j+1}":np.asarray([m["effective_indices"][j] for m in modes])
                           for j in range(len(modes[0]["effective_indices"]))}
                    extra.append(dict(name=end+" wave port · effective indices",x=axis,
                                      xunit="GHz",yunit="index",lines=lines))
                extra.append(dict(name=end+" wave port · projection mismatch",x=axis,
                                  xunit="GHz",yunit="fraction",lines={
                                      "Worst terminal":np.asarray([max(m["projection_error"]) for m in modes])}))
            for key in ("acceleration","recycling","adaptive_sweep","factorization","pivot_fallback_indices","sidewalls","shield","frequency_workers","via_geometry","foil_thickness_mm"):
                if key in details:
                    result[key]=details[key]
            for key in ("window_mm","ports","mesh","removed_delay_ps","max_relative_residual","field_frequency_hz","dielectrics"):
                result[key]=details[key]
        result["warnings"].extend(details.get("warnings",[]))
        for name in ("impedance_diff_ohm","impedance_common_ohm","input_order","touchstone","fixtures","inverse_gain_product"):
            if name in details:
                result[name]=details[name]
        result["output_order"] = ["near+","near-","far+","far-"]
        from .touchstone import write_v2
        network.write(out/"channel.s4p",f,s,z0)
        write_v2(out/"channel.ts",f,s,z0)
        result["undefined_matrix_samples"]=network.matrices(out/"matrices.csv",f,s,z0)
        with (out/"sweep.csv").open("w",newline="") as fh:
            writer=csv.writer(fh)
            writer.writerow(traces)
            writer.writerows(zip(*traces.values()))
        report.network(out/"report.html",result,traces,extra,details)
    if imported is not None:
        result["board_import"] = dict(format=format_name, file=([row["file"] for row in [*source_board["stackup"][::2],*source_board.get("drills",[])]] if format_name=="gerber" else source_board["file"]),
                                      warnings=imported["warnings"], split_nets=imported["split_nets"],
                                      unresolved=imported["unresolved"])
    for warning in result.get("warnings",[]):
        event("warning",str(warning))
    save(out/"summary.json",result)
    save(out/"manifest.json",dict(version=__version__,python=sys.version,options={k:str(v) if isinstance(v,Path) else v for k,v in vars(args).items()},
        source=str(source),sha256=hashes[str(source)],input_hashes=hashes,
        packages={p:metadata.version(p) for p in
                  ("numpy","scipy","scikit-rf","scikit-fem","shapely","sexpdata","meshio")}))
    if getattr(args,"pdf",False):
        from .pdf_export import export
        export(out)
    print(out/"summary.json")
    print(json.dumps({k:v for k,v in result.items() if isinstance(v,(int,float)) or
                      k in ("warnings","nyquist","checks","data")},indent=2))


def arguments(argv=None):
    parser=argparse.ArgumentParser(description="OpenEMLab Â· headless engineering preview")
    sub=parser.add_subparsers(dest="study",required=True)
    for kind in ("dc","board","solid","pair","route","autopair","network","cascade","timing","wave","workflow","charging","rfscene","assembly3d","jobqueue","pdnedit","rom","electromotor","scatter","foil","package3d","powerfault","bus","flex","heatcontrol","planarfilter","ami","prism","mcad","codesign","touchcell","particle","linkmargin","thermalblock","ibispkg","planarwave","pads","defgrid","multipole","correlation","portstudy","wavecell","cosim","fabcheck","harmonic","busbar","magnetics","cadbridge","powerchain","fieldwire","boardedit","buildup","vibration","thermobow","rfarray","cable","optimize","review","escalate","duct","cavity","statistical","interposer","pdn","airflow","diegrid","gerber","burst","serial","powergrid","enclosure","warpage","weave","memorycheck","scope","audit","pair3d","cutout","compare","deembed","rules","heatnet","rails","experiment","schematic","planes","circuit","campaign","fdtd","reliability","ipc","ibis","cooling","memory","macromodel","receiver","rfheat","poweraware","package","filters","mission","osfp","layout","allegro","odb","mtrl","twoline","condition"):
        p=sub.add_parser(kind,aliases=["channels"] if kind=="osfp" else [])
        if kind=="osfp":
            p.set_defaults(study="osfp")
        p.add_argument("--log-level",choices=["info","warning","error"],default="info",help="Minimum severity in events.jsonl")
        p.add_argument("--log-contains",default="",help="Keep log messages containing this text, ignoring case")
        p.add_argument("--pdf",action="store_true",help="Print generated report to PDF via optional Playwright and Chromium")
        p.add_argument("input",help="JSON study or single-ended Touchstone for network")
        p.add_argument("-o","--out",default="runs/"+kind)
        if kind in ("dc","board"):
            p.add_argument("--fields",action="store_true")
        if kind in ("network","route","autopair","pair","cascade","pair3d","cutout","deembed","condition"):
            p.add_argument("--mask",help="JSON with piecewise insertion and return loss limits")
            p.add_argument("--tdr-ps",type=float,help="TDR rise time in ps")
            p.add_argument("--rate",type=float,help="MT/s for Nyquist marker")
            p.add_argument("--max-il",type=float,help="maximum positive insertion loss, dB")
            p.add_argument("--min-rl",type=float,help="minimum positive return loss, dB")
        if kind=="network":
            p.add_argument("--order",type=int,nargs=4,
                           help="1-based near+, near-, far+, far-")
            p.add_argument("--z0",type=float,help="renormalize single-ended ports in ohms")
    return parser.parse_args(argv)


def main():
    try:
        run(arguments())
    except (ValueError,KeyError,OSError,TypeError) as error:
        raise SystemExit(f"Study failed: {error}") from error


if __name__=="__main__":
    main()
