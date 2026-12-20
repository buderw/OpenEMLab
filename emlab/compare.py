"""Compare calibrated files or independently perturb a routed field mesh."""
import csv
import json
from pathlib import Path
from time import perf_counter
import numpy as np
from . import cutout, network, report


def compare(f, a, b):
    """Complex errors on the same grid. Phase difference is the shorter arc."""
    x,y=network.T@a@network.T.T,network.T@b@network.T.T
    def delay(m):
        return -np.gradient(np.unwrap(np.angle(m[:,1,0])),f)*1e12/(2*np.pi)
    dx,dy=x[:,1,0],y[:,1,0]
    delta=abs(x-y)
    return dict(insertion_dB=abs(network.db(dx)-network.db(dy)),
                reflection=np.maximum(delta[:,0,0],delta[:,1,1]),
                phase_deg=abs(np.angle(dx*np.conj(dy),deg=True)),
                delay_ps=abs(delay(x)-delay(y)),conversion=delta[:,3,0],
                max_complex=delta.max(axis=(1,2)))


def solve(spec,out):
    base=spec.get("cutout")
    variants=spec.get("variants",[])
    files=spec.get("references",[])
    if base is None and variants:
        raise ValueError("Variants need a base cutout.")
    auto=spec.get("auto_refine")
    if auto is not None:
        if variants or base is None or not isinstance(auto,dict):
            raise ValueError("Choose auto_refine with a base cutout and no manual variants.")
        factor=float(auto.get("factor",.8))
        steps=auto.get("steps",3)
        if not .5<=factor<1 or type(steps)!=int or not 2<=steps<=7:
            raise ValueError("Use 2..7 refinements with 0.5 <= factor < 1.")
        variants=[dict(name=f"Grid {i}",mesh_mm=base["mesh_mm"]*factor**i) for i in range(1,steps+1)]
    levels=auto.get("wave_steps",0) if auto is not None else 0
    if type(levels)!=int or levels not in ((0,2,3,4,5,6,7) if (base or {}).get("local_port_mesh") else (0,2,3)) or (levels and
            (base.get("port_mode")!="wave" or base.get("port_refinements",0)!=0)):
        raise ValueError("wave_steps requires 2..3 levels (up to 7 for local_port_mesh) starting at wave level zero")
    count=levels+int(base is not None)+len(variants)+len(files)
    if not 2<=count<=(12 if levels>3 else 8):
        raise ValueError("Check the number of comparison studies.")
    z0=float(base.get("z0_ohm",50) if base is not None else spec.get("z0_ohm",50))
    f=None
    samples={}
    metadata={}
    traces={}
    def add(name,hz,s,info):
        nonlocal f
        if not isinstance(name,str) or not name.strip() or name in samples or name.lstrip().startswith(("=","+","-","@")):
            raise ValueError("Provide unique study names.")
        if f is None:
            f=hz
        if not np.array_equal(f,hz):
            raise ValueError("Use identical frequency grids for comparison.")
        result,curves,_=network.analyze(hz,s,z0)
        samples[name]=s
        metadata[name]={**info,"network":result}
        traces[name]=curves
    limits={"insertion_dB":.1,"reflection":.01,"phase_deg":2.}
    def assess(a,b):
        metrics=compare(f,samples[a],samples[b])
        peaks={key:dict(value=float(vals.max()),frequency_Hz=float(f[vals.argmax()])) for key,vals in metrics.items()}
        reliable=all(traces[k]["insertion_loss_dB"].max()<60 for k in (a,b))
        passed=reliable and all(peaks[key]["value"]<=limit for key,limit in limits.items())
        return metrics,dict(peaks=peaks,away_from_nulls=bool(reliable),within_targets=bool(passed))
    streak=0
    history=[]
    port_history=[]
    cross=[]
    port_streak=0
    def progress(done=False):
        if auto is None:
            return
        snapshot=dict(studies=[dict(name=k,edges=v["mesh"]["free_edges"],seconds=v["elapsed_s"])
                               for k,v in metadata.items() if "mesh" in v],
                      xy=history, wave=port_history, cross=cross)
        (Path(out)/"progress.json").write_text(json.dumps(snapshot,indent=2),encoding="utf8")
        refresh="" if done else '<meta http-equiv="refresh" content="3">'
        html='<!doctype html><meta charset="utf-8">'+refresh+'<title>Refinement</title><h1>Refinement history</h1>'
        html+='<p>Peak change relative to target. The vertical line marks the limit.</p>'
        for entry in history+port_history+cross:
            html+=f'<h2>{entry["current"]}</h2>'
            for key,limit in limits.items():
                ratio=entry["peaks"][key]["value"]/limit
                color="#177867" if ratio<=1 else "#b44927"
                html+=f'<p>{key} {ratio:.3g}x</p><div style="width:50%;border-right:2px solid black"><div style="background:{color};height:12px;width:{min(195,100*ratio)}%"></div></div>'
        (Path(out)/"progress.html").write_text(html,encoding="utf8")
    if base is not None:
        for option in [dict(name="Base"),*variants]:
            if set(option)-{"name","mesh_mm","cells_per_ply","air_mm","curve_tolerance_mm","refine",
                            "volume_mesher","via_refine","edge_refinement_mm","ply_grading","port_refinements","port_mode","sidewalls"}:
                raise ValueError("Only mesh, curve tolerance, air, feed and boundary settings may vary.")
            settings={k:v for k,v in option.items() if k!="name"}
            start=perf_counter()
            r=cutout.solve(dict(base,**settings))
            add(option["name"],np.array(r["frequency_hz"]),np.array(r["s_real"])+1j*np.array(r["s_imag"]),
                dict(changes=settings,mesh=r["mesh"],elapsed_s=perf_counter()-start,
                     max_relative_residual=r["max_relative_residual"],warnings=r["warnings"]))
            if auto is not None and len(samples)>1:
                previous,current=list(samples)[-2:]
                _,check=assess(previous,current)
                finer=metadata[current]["mesh"]["free_edges"]>metadata[previous]["mesh"]["free_edges"]
                streak=streak+1 if finer and check["within_targets"] else 0
                history.append(dict(previous=previous,current=current,more_edges=finer,**check))
            progress()
            if streak>=2:
                break
        # Hold the last volume grid fixed while refining the transverse port basis.
        for level in range(1,levels+1):
            previous=list(samples)[-1]
            current=f"Wave {level}"
            start=perf_counter()
            settings=dict(settings,port_refinements=level)
            r=cutout.solve(dict(base,**settings))
            add(current,np.array(r["frequency_hz"]),np.array(r["s_real"])+1j*np.array(r["s_imag"]),
                dict(changes=settings,mesh=r["mesh"],elapsed_s=perf_counter()-start,
                     max_relative_residual=r["max_relative_residual"],warnings=r["warnings"]))
            _,check=assess(previous,current)
            fixed=metadata[previous]["mesh"]["free_edges"]==r["mesh"]["free_edges"]
            port_streak=port_streak+1 if fixed and check["within_targets"] else 0
            port_history.append(dict(previous=previous,current=current,fixed_edges=fixed,**check))
            progress()
            if port_streak>=2:
                break
        if levels and auto.get("cross_check"):
            # Re-evaluate the previous grids at the final transverse correction.
            final = current
            names = []
            for i, step in enumerate(history[-2:]):
                name = f"Cross {i}"
                opts = dict(metadata[step["previous"]]["changes"],port_refinements=level)
                start = perf_counter()
                r = cutout.solve(dict(base, **opts))
                add(name,np.array(r["frequency_hz"]),np.array(r["s_real"])+1j*np.array(r["s_imag"]),
                    dict(changes=opts,mesh=r["mesh"],elapsed_s=perf_counter()-start,
                         max_relative_residual=r["max_relative_residual"],warnings=r["warnings"]))
                names.append(name)
            for a,b in zip(names,names[1:]+[final]):
                _,check=assess(a,b)
                cross.append(dict(previous=a,current=b,**check))
        progress(done=True)
    for item in files:
        hz,s,_,info=network.read_info(item["file"],item.get("order"),z0)
        add(item["name"],hz,s,dict(file=item["file"],ports=info))
    anchor=next(iter(samples))
    comparisons={}
    rows=[]
    checks=[]
    for name in list(samples)[1:]:
        metrics,comparisons[name]=assess(anchor,name)
        check=comparisons[name]
        for key,limit in limits.items():
            peak=check["peaks"][key]
            checks.append(dict(comparison=f"{name} vs {anchor}",metric=f"{key} at {peak['frequency_Hz']/1e9:g} GHz",
                               value=peak["value"],limit=limit,passed=peak["value"]<=limit))
        if not check["away_from_nulls"]:
            checks.append(dict(comparison=f"{name} vs {anchor}",metric="Peak insertion loss (dB, must be below 60)",
                               value=float(max(traces[k]["insertion_loss_dB"].max() for k in (anchor,name))),
                               limit=60.,passed=False))
        for i,hz in enumerate(f):
            rows.append([name,hz,*[vals[i] for vals in metrics.values()]])
    with (Path(out)/"comparison.csv").open("w",newline="",encoding="utf8") as stream:
        writer=csv.writer(stream)
        writer.writerow(["against_base","frequency_Hz",*metrics])
        writer.writerows(rows)
    result=dict(base=anchor,studies=len(samples),targets=limits,comparisons=comparisons,
                outside_targets=sum(not v["within_targets"] for v in comparisons.values()),
                inputs=metadata,warnings=["Each comparison uses the first study as reference. Agreement alone cannot establish accuracy. Check port polarity and reference planes."])
    if auto is not None:
        result["refinement"]=dict(stable_xy=streak>=2,steps=history)
        if levels:
            result["refinement"].update(stable_wave=port_streak>=2,wave_steps=port_history,
                                        stable_both=port_streak>=2 and streak>=2)
            if cross:
                ok=all(c["within_targets"] for c in cross)
                result["refinement"]["cross_checks"]=cross
                result["refinement"]["stable_both"] &= ok
                if not ok:
                    result["warnings"].append("XY cross-check at final port level failed.")
            result["headline"]=("Refinement checks passed" if result["refinement"]["stable_both"]
                                else "Refinement checks incomplete")
            if port_streak<2:
                result["warnings"].append("Wave profile stability target not reached before step limit.")
        if streak<2:
            result["warnings"].append("XY stability target not reached before step limit.")
    charts=[]
    for key,label,unit in [("insertion_loss_dB","Differential insertion loss","dB"),
             ("return_loss_near_dB","Near return loss","dB"),("return_loss_far_dB","Far return loss","dB"),
             ("Scd21_dB","Differential to common","dB"),("group_delay_ps","Group delay","ps")]:
        charts.append(dict(name=label,x=f/1e9,xunit="GHz",yunit=unit,lines={k:v[key] for k,v in traces.items()}))
    report.render(Path(out)/"report.html","Channel comparison",result,charts,acceptance=checks)
    return result
