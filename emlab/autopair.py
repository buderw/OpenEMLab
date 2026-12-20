"""Automatic uniform line and full-wave discontinuity cascade for one routed pair."""
from hashlib import sha256
from pathlib import Path

import numpy as np
import skrf as rf

from . import cutout, hybrid, pair, routes, portstudy
from .board import _positive


def _policy(spec,f):
    cfg=spec["via_convergence"]
    window=spec.get("window")
    if not isinstance(window,dict):
        raise ValueError("Provide window parameters for via convergence.")
    if not isinstance(cfg,dict) or set(cfg)!={"margin_mm","target_mm","max_passes","required_changes","limits"}:
        raise ValueError("Specify via_convergence margin_mm, target_mm, max_passes, required_changes and limits.")
    if len(f)<3 or "adaptive_sweep" in window or "via_refine" in window or window.get("volume_mesher","extruded")!="extruded":
        raise ValueError("Use three or more direct samples, extruded mesh and no fixed via_refine.")
    steps,passes=cfg["required_changes"],cfg["max_passes"]
    if type(steps)!=int or type(passes)!=int or not 2<=steps<=passes<=5:
        raise ValueError("Use 2 <= required_changes <= max_passes <= 5.")
    if not isinstance(cfg["limits"],dict) or set(cfg["limits"])!={"reflection","transmission","conversion","delay_ps"}:
        raise ValueError("Specify reflection, transmission, conversion and delay_ps limits.")
    for name in ("margin_mm","target_mm"):
        _positive(cfg[name],name)
    for name,value in cfg["limits"].items():
        _positive(value,name)
    return cfg


def _failures(rows,policy):
    failures=[]
    steps=policy["required_changes"]
    for row in rows[-steps-1:]:
        n=row["passes"]
        if row["max_singular_value"]>1.00001:
            failures.append(f"pass {n} passivity")
        if row["max_reciprocity_error"]>1e-6:
            failures.append(f"pass {n} reciprocity")
    for row in rows[-steps:]:
        if "change" in row:
            for key,limit in policy["limits"].items():
                value=row["change"][key]
                if value>limit:
                    failures.append(f"pass {row['passes']} {key} {value:.6g} > {limit:g}")
    return ", ".join(failures) or "too few distinct meshes"


def _window(settings,policy):
    result=cutout.solve(settings)
    if not policy or not result["via_geometry"]:
        return result,None
    rows=[]
    previous=None
    for n in range(policy["max_passes"]+1):
        if n:
            local=dict(margin_mm=policy["margin_mm"],target_mm=policy["target_mm"],passes=n)
            result=cutout.solve(dict(settings,via_refine=local))
        mesh=result["mesh"]
        s=portstudy._modes(result)
        if rows and mesh["free_edges"]<=rows[-1]["free_edges"]:
            raise ValueError(f"Via mesh stopped growing. Reduce target_mm. {_failures(rows,policy)}")
        row=dict(passes=n,free_edges=mesh["free_edges"],tetrahedra=mesh["tetrahedra"],
                 max_singular_value=float(np.linalg.svd(s,compute_uv=False).max()),
                 max_reciprocity_error=float(abs(s-s.transpose(0,2,1)).max()))
        if n:
            row["change"]=portstudy._errors(np.asarray(result["frequency_hz"]),s,previous)
        rows.append(row)
        if portstudy._stable(rows,policy["required_changes"],policy["limits"]):
            return result,dict(history=rows,selected=local,limits=policy["limits"],
                               required_changes=policy["required_changes"])
        previous=s
    raise ValueError(f"Via refinement failed in {settings['name']}. {_failures(rows,policy)}")


def _audit_line(settings,params,window,length,f):
    """Compare a centered portion of a uniform line at identical reference planes."""
    meta=params["route_metadata"]
    layers=[meta["layer"],*meta["reference_layers"]]
    left,y0,right,y1=settings["line_bounds_mm"]
    width=min(length,right-left)
    start=round((left+right-width)/2,6)
    end=round((left+right+width)/2,6)
    if end<=start:
        raise ValueError("Line audit length is below the board grid resolution.")
    shared={k:v for k,v in settings.items() if k not in hybrid._LINE}
    for k in ("line_bounds_mm","type","name"):
        shared.pop(k,None)
    options={k:v for k,v in window.items() if k not in ("refine","via_refine","near_layers","far_layers")}
    control=dict(shared,**options,near_layers=layers,far_layers=layers,bounds_mm=[start,y0,end,y1])
    model=cutout.solve(control)
    line=pair.solve(dict(params,length_mm=end-start))
    if not all(np.array_equal(m["frequency_hz"],f) and m["z0_ohm"]==settings["z0_ohm"]
               for m in (model,line)):
        raise ValueError("Line audit needs equal sample grids and impedance.")
    a,b=portstudy._modes(model),portstudy._modes(line)
    return dict(bounds_mm=control["bounds_mm"],layers=layers,free_edges=model["mesh"]["free_edges"],
                errors=portstudy._errors(f,a,b),
                reflection=np.maximum(abs(a[:,0,0]-b[:,0,0]),abs(a[:,1,1]-b[:,1,1])).tolist(),
                transmission=np.maximum(abs(a[:,1,0]-b[:,1,0]),abs(a[:,0,1]-b[:,0,1])).tolist(),
                conversion=abs(a[:,2:,:2]-b[:,2:,:2]).max(axis=(1,2)).tolist(),
                warnings=model["warnings"])


def solve(spec):
    grid = {"line_audit_mm","via_convergence","frequency_hz","start_hz","stop_hz","points","z0_ohm","loss_mask"}
    f = pair._frequencies(spec)
    if len(f) < 2 or f[0] <= 0:
        raise ValueError("Use at least two positive frequencies for hybrid channels.")
    z = pair._number(spec, "z0_ohm", 50, minimum=1e-6, maximum=1e6)
    policy=_policy(spec,f) if "via_convergence" in spec else None
    board = Path(spec["board"])
    digest = sha256(board.read_bytes()).hexdigest()
    sections = hybrid.expand({k:v for k,v in spec.items() if k not in grid}, single=True)
    audit=None
    if "line_audit_mm" in spec:
        audit=_positive(spec["line_audit_mm"],"line_audit_mm")
        if len(f)<3 or "adaptive_sweep" in spec["window"]:
            raise ValueError("Line audit needs at least three direct frequencies.")
    plan = []
    warnings = ["Ideal modal joins. Check sensitivity to window boundaries, port profiles and mesh.",
                "Only the selected rectangle is modeled. Inspect adjacent returns and omitted aggressors."]
    channel = None
    for section in sections:
        settings = dict(section, frequency_hz=f.tolist(), z0_ohm=z)
        if section["type"] == "kicad":
            params = routes.extract(settings)
            result = pair.solve(params)
            detail = dict(method="quasi-TEM", bounds_mm=section["line_bounds_mm"],
                          layer=params["route_metadata"]["layer"], length_mm=params["length_mm"],
                          gap_mm=params["gap_mm"], width_mm=params["width_mm"],
                          impedance_diff_ohm=result["impedance_diff_ohm"])
            if audit:
                detail["line_audit"]=_audit_line(settings,params,spec["window"],audit,f)
                warnings.append("Line audits compare centered uniform spans. Their errors include foil, mesh and boundary effects.")
        else:
            result,study = _window(settings,policy)
            detail = dict(method="Maxwell", bounds_mm=section["bounds_mm"],
                          near_layers=section["near_layers"], far_layers=section["far_layers"],
                          mesh=result["mesh"], max_relative_residual=result["max_relative_residual"])
            if study:
                section["via_refine"]=study["selected"]
                detail["via_convergence"]=study
                warnings.append("Via checks cover local XY resolution only. Verify layer depth and join sensitivity independently.")
        if sha256(board.read_bytes()).hexdigest() != digest:
            raise ValueError("Board changed during channel extraction.")
        if not np.array_equal(f, result["frequency_hz"]) or z != result["z0_ohm"]:
            raise ValueError("Inconsistent section grid or impedance.")
        s = np.asarray(result["s_real"])+1j*np.asarray(result["s_imag"])
        block = rf.Network(f=f, f_unit="hz", s=s, z0=z)
        try:
            channel = block if channel is None else rf.network.cascade(channel, block)
        except np.linalg.LinAlgError as error:
            raise ValueError("Singular internal port connection.") from error
        if not np.isfinite(channel.s).all():
            raise ValueError("Nonfinite hybrid response.")
        plan.append(detail)
        warnings.extend(result.get("warnings", []))
    if policy and not any("via_convergence" in detail for detail in plan):
        raise ValueError("No plated barrels in the selected windows for via_convergence.")
    return dict(frequency_hz=f.tolist(), z0_ohm=z, s_real=channel.s.real.tolist(),
                s_imag=channel.s.imag.tolist(), port_order=["near+","near-","far+","far-"],
                route_plan=dict(board=str(board), sha256=digest, nets=spec["nets"], sections=plan),
                section_inputs=sections, warnings=list(dict.fromkeys(warnings)))
