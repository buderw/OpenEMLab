"""Two-way mixed-mode convergence and straight-line reference checks."""
import csv
from pathlib import Path

import numpy as np
import shapely as sh

from . import board, cutout, network, pair, report, routes

_TERMS={"SDD11":(0,0),"SDD22":(1,1),"SDD21":(1,0),"SDD12":(0,1),
        "SCD21":(3,0),"SCD12":(2,1),"SCD11":(2,0),"SCD22":(3,1)}
_MESH={"mesh_mm","cells_per_ply","edge_refinement_mm","port_refinements","refine","via_refine"}


def _reference(cfg,cells):
    if cfg.get("finite_foil") or cfg.get("conductor","pec")!="pec":
        raise ValueError("Use PEC sheets for a matched straight control.")
    bounds=cfg["bounds_mm"]
    line=routes.extract(dict(cfg,line_bounds_mm=bounds))
    meta=line["route_metadata"]
    # Reject extra copper and holes, including same-net islands outside the
    # three-height halo that is normally checked by the line extractor.
    pcb=board.Board(cfg)
    pcb.build(set(pcb.inventory()["named_nets"]))
    window=sh.box(*bounds)
    keys={(name,meta["layer"]) for name in cfg["nets"]}
    for layer in meta["reference_layers"]:
        key=(cfg["reference_net"],layer)
        keys.add(key)
        if not pcb.copper[key].covers(window):
            raise ValueError("Reference must cover the complete control window.")
    if any(key not in keys and geom.intersection(window).area>0 for key,geom in pcb.copper.items()) or any(
            v.bore.intersects(window) for v in pcb.barrels):
        raise ValueError("Only traces and adjacent solid references allowed in the control.")
    if type(cells)!=int or not 4<=cells<=64:
        raise ValueError("Use 4 to 64 starting cells per height.")
    return [pair.solve(dict(line,thickness_mm=0,rho_ohm_m=0,cells_per_height=n))
            for n in (cells,2*cells)]


def _modes(model):
    s=np.asarray(model["s_real"])+1j*np.asarray(model["s_imag"])
    return network.T@s@network.T.T


def _delay(f,s):
    # Interval derivative at midpoint, shared by all studies and references.
    phase=np.angle(s[1:]*s[:-1].conjugate())
    if np.min(abs(s))<1e-7 or np.max(abs(phase))>=.9*np.pi:
        raise ValueError("Unresolved delay near a null or phase wrap. Refine the sweep or restrict the band.")
    return -phase*1e12/(2*np.pi*np.diff(f))


def _errors(f,s,ref):
    delta=abs(s-ref)
    idx=int(np.argmax(np.max(delta[:,:,:2],axis=(1,2))))
    return dict(reflection=float(max(delta[:,0,0].max(),delta[:,1,1].max())),
                transmission=float(max(delta[:,1,0].max(),delta[:,0,1].max())),
                conversion=float(delta[:,2:,:2].max()),
                delay_ps=float(max(abs(_delay(f,s[:,i,j])-_delay(f,ref[:,i,j])).max()
                                   for i,j in ((1,0),(0,1)))),
                worst_complex_hz=float(f[idx]))


def _plan(cfg):
    plan=cfg["auto_refine"]
    keys={"start_columns","column_step","start_cells_per_ply","max_levels"}
    if ("levels" in cfg or not isinstance(plan,dict) or set(plan)!=keys or
            any(type(v)!=int or v<1 for v in plan.values()) or not cfg.get("anchor_grid")):
        raise ValueError("auto_refine needs anchor_grid, positive integer plan fields and no levels.")
    n=plan["max_levels"]
    start=plan["start_cells_per_ply"]
    if not 3<=n<=8 or start+(n-1)//2>8:
        raise ValueError("Use 3 to 8 levels and at most 8 cells per ply.")
    width=cfg["bounds_mm"][2]-cfg["bounds_mm"][0]
    return [dict(mesh_mm=width/(plan["start_columns"]+((i+1)//2)*plan["column_step"]),
                 cells_per_ply=start+i//2) for i in range(n)]


def _stable(rows,steps,limits):
    if len(rows)<=steps:
        return False
    return all(row["max_singular_value"]<=1.00001 and row["max_reciprocity_error"]<=1e-6
               for row in rows[-steps-1:]) and all(
        row["change"][key]<=limits[key] for row in rows[-steps:]
        for key in ("reflection","transmission","conversion","delay_ps"))


def solve(spec,out=None):
    base=spec["control"]
    f=np.asarray(base["frequency_hz"],float)
    if (f.ndim!=1 or not 3<=len(f)<=101 or not np.isfinite(f).all()
            or f[0]<=0 or np.any(np.diff(f)<=0)):
        raise ValueError("Provide 3 to 101 increasing positive frequencies.")
    checks=[]
    charts=[]
    curves={}
    summaries={}
    refinement={}
    warnings=["Independent 2D line and 3D finite window. Differences include boundary and model error.",
              "Interval delays require resolved phase. Repeat with finer frequency spacing to exclude aliasing.",
              "The last mesh change cannot bound common systematic errors. No measurement or launch calibration."]
    def check(label,err):
        for key in ("reflection","transmission","conversion","delay_ps"):
            limit=spec["limits"][key]
            if type(limit) not in (float,int) or not 0<=limit<np.inf:
                raise ValueError("Use finite nonnegative tolerances.")
            checks.append(dict(comparison=label,metric=key,value=err[key],limit=limit,
                               passed=bool(err[key]<=limit)))

    coarse,reference=_reference(base,spec.get("reference_cells",12))
    ref=_modes(reference)
    curves["2D reference"]=ref
    resolution=_errors(f,ref,_modes(coarse))
    check("2D refinement",resolution)
    for case in ("control","transition"):
        if case not in spec:
            continue
        cfg=spec[case]
        if any(key in cfg for key in ("adaptive_sweep","remove_delay_ps","recycling")):
            raise ValueError("Use direct samples at physical reference planes.")
        if not np.array_equal(cfg.get("frequency_hz",f),f):
            raise ValueError("Use a common frequency grid.")
        if cfg.get("z0_ohm",50)!=base.get("z0_ohm",50):
            raise ValueError("Use a common port impedance.")
        auto="auto_refine" in cfg
        if auto and case!="transition":
            raise ValueError("Use auto_refine only for the transition.")
        levels=_plan(cfg) if auto else cfg["levels"]
        if not auto and not 2<=len(levels)<=6:
            raise ValueError("Specify two to six mesh levels.")
        steps=cfg.get("required_changes",2 if auto else 1)
        if type(steps)!=int or not (2 if auto else 1)<=steps<len(levels):
            raise ValueError("Invalid required_changes for this mesh plan.")
        settings={k:v for k,v in cfg.items() if k not in ("levels","required_changes","auto_refine")}
        stop="level_limit"
        rows=[]
        previous=None
        for i,level in enumerate(levels):
            if not isinstance(level,dict) or not level or set(level)-_MESH:
                raise ValueError("Only mesh controls may vary by level.")
            try:
                model=cutout.solve(dict(settings,frequency_hz=f.tolist())|level)
            except cutout.MeshLimitError as exc:
                if not auto or not rows:
                    raise
                warnings.append(str(exc))
                stop="mesh_limit"
                break
            if not np.array_equal(model["frequency_hz"],f):
                raise ValueError("Frequency mismatch.")
            mesh=model["mesh"]
            if rows and mesh["free_edges"]<=rows[-1]["free_edges"]:
                raise ValueError("Each mesh must increase free edges. Check rounding and pitch.")
            label=f"{case} {i+1}"
            s=_modes(model)
            curves[label]=s
            row=dict(label=label,mesh_settings=level,free_edges=mesh["free_edges"],tetrahedra=mesh["tetrahedra"],
                     max_residual=model["max_relative_residual"],
                     max_singular_value=float(np.linalg.svd(s,compute_uv=False).max()),
                     max_reciprocity_error=float(abs(s-s.transpose(0,2,1)).max()),
                     peak_conversion=float(abs(s[:,2:,:2]).max()))
            if case=="control":
                row["reference_error"]=_errors(f,s,ref)
                if i==len(levels)-1:
                    check("3D control vs 2D",row["reference_error"])
            if previous is not None:
                row["change"]=_errors(f,s,previous)
                if not auto and i>=len(levels)-steps:
                    label_change="last mesh change" if steps==1 else f"meshes {i} to {i+1}"
                    check(case+" "+label_change,row["change"])
            if row["max_singular_value"]>1.00001 or row["max_reciprocity_error"]>1e-6:
                warnings.append(label+" has a passivity or reciprocity discrepancy.")
            warnings.extend(model["warnings"])
            previous=s
            rows.append(row)
            if auto and _stable(rows,steps,spec["limits"]):
                stop="stable"
                break
        if auto:
            if stop=="stable" and not all(item["passed"] for item in checks):
                stop="control_failed"
            for j in range(max(1,len(rows)-steps),len(rows)):
                check(f"transition meshes {j} to {j+1}",rows[j]["change"])
            refinement=dict(stop=stop,completed=len(rows),planned=len(levels),required_changes=steps,
                            selected_mesh=rows[-1]["mesh_settings"] if stop=="stable" else None)
            checks.append(dict(comparison="Automatic refinement",metric="unmet stability requirement",
                               value=int(stop!="stable"),limit=0,passed=stop=="stable"))
            if stop=="stable":
                refinement["cutout"]=dict(settings,frequency_hz=f.tolist())|rows[-1]["mesh_settings"]
            else:
                warnings.append(f"Automatic refinement stopped ({stop}). No mesh selected.")
        summaries[case]=rows
    failed=sum(not row["passed"] for row in checks)
    result=dict(headline=f"{failed} of {len(checks)} sampled comparisons outside tolerance",
                failed_checks=failed,checks=checks,studies=summaries,refinement=refinement,reference_change=resolution,
                reference_impedance_ohm=reference["impedance_diff_ohm"],
                warnings=list(dict.fromkeys(warnings)),assumptions=spec)
    if out:
        root=Path(out)
        root.mkdir(parents=True,exist_ok=True)
        with (root/"convergence.csv").open("w",newline="",encoding="utf8") as stream:
            writer=csv.writer(stream)
            writer.writerow(["study","Hz","term","real","imag","delay_interval_end_Hz","delay_ps"])
            for label,s in curves.items():
                for term,(i,j) in _TERMS.items():
                    values=s[:,i,j]
                    delay=_delay(f,values) if term in ("SDD12","SDD21") else []
                    for k,v in enumerate(values):
                        extra=[f[k+1],delay[k]] if k<len(delay) else ["",""]
                        writer.writerow([label,f[k],term,v.real,v.imag,*extra])
        for term in ("SDD11","SDD21","SCD21"):
            i,j=_TERMS[term]
            charts.append(dict(name=term,x=f*1e-9,xunit="GHz",yunit="dB",
                               lines={label:network.db(s[:,i,j]) for label,s in curves.items()}))
            charts.append(dict(name=term+" control error",x=f*1e-9,xunit="GHz",yunit="absolute complex difference",
                               lines={label:abs(s[:,i,j]-ref[:,i,j]) for label,s in curves.items()
                                      if label.startswith("control")}))
        charts.append(dict(name="Forward interval group delay",x=(f[:-1]+f[1:])*5e-10,xunit="GHz",yunit="ps",
                           lines={label:_delay(f,s[:,1,0]) for label,s in curves.items()}))
        report.render(root/"report.html","Port and mesh validation",result,charts,acceptance=checks)
    return result
