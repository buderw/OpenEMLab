"""Named differential channel variants, reusable solves and sampled waveform overlays."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from importlib import import_module, metadata
from pathlib import Path
from time import perf_counter
import csv
import json
import re
import sys
import tempfile
from zipfile import BadZipFile
import numpy as np
from . import network,report


def variants(spec):
    items=spec["variants"]
    if not isinstance(items,list) or not 2<=len(items)<=32:
        raise ValueError("Provide 2..32 named variants.")
    resolved={}
    for item in items:
        key=item["name"]
        if not re.fullmatch(r"[A-Za-z][A-Za-z0-9_ -]{0,63}",key) or key in resolved:
            raise ValueError("Use unique alphanumeric variant names starting with a letter.")
        parent=item.get("parent")
        if parent is not None and parent not in resolved:
            raise ValueError("Declare the parent before its children.")
        if set(item)-{"name","parent","settings"}:
            raise ValueError("Put overrides under settings.")
        resolved[key]={**resolved.get(parent,spec.get("base",{})),**item.get("settings",{})}
    return resolved


def fingerprint():
    # Include solver code and dependencies, even on uncommitted working trees.
    h=sha256(sys.version.encode())
    for p in sorted(Path(__file__).parent.glob("*.py")):
        h.update(p.name.encode())
        h.update(p.read_bytes())
    for pkg in ("numpy","scipy","scikit-rf","scikit-fem","shapely","sexpdata"):
        h.update(metadata.version(pkg).encode())
    return h.hexdigest()


def signature(study,settings,build):
    attachments={}
    for k in ("board","file"):
        if k in settings:
            attachments[k]=sha256(Path(settings[k]).read_bytes()).hexdigest()
    data=json.dumps([study,settings,build,attachments],allow_nan=False,sort_keys=True)
    return sha256(data.encode()).hexdigest()


def compute(study,settings):
    if study=="network":
        if set(settings)-{"file","order","z0_ohm"}:
            raise ValueError("Network variants accept file, order and z0_ohm.")
        f,s,z=network.read(settings["file"],settings.get("order"),settings.get("z0_ohm",50))
        return f,s,z,[],{}
    notices=[]
    if study=="route":
        from .routes import extract
        settings=extract(settings)
        notices=settings["route_metadata"].get("warnings",[])
        study="pair"
    data=import_module("emlab."+study).solve(settings)
    s=np.asarray(data["s_real"])+1j*np.asarray(data["s_imag"])
    stats={k:int(v) for k,v in data.get("mesh",{}).items() if isinstance(v,int)}
    return np.asarray(data["frequency_hz"]),s,data["z0_ohm"],notices+data.get("warnings",[]),stats


def solve(spec,out):
    study=spec["study"]
    if study not in ("pair","route","cutout","pair3d","network"):
        raise ValueError("Unsupported channel type.")
    workers=spec.get("workers",1)
    if type(workers)!=int or workers not in (1,2):
        raise ValueError("Use one or two local workers.")
    out=Path(out)
    cache=out/"cache"
    cache.mkdir(exist_ok=True,parents=True)
    designs=variants(spec)
    build=fingerprint()
    ids={name:signature(study,settings,build) for name,settings in designs.items()}
    jobs={ids[name]:settings for name,settings in designs.items()}

    def work(key):
        start=perf_counter()
        dest=cache/(key+".npz")
        hit=False
        if dest.exists():
            try:
                with np.load(dest,allow_pickle=False) as data:
                    f,s,z=data["f"],data["s"],float(data["z"])
                    warnings,profile=json.loads(str(data["extra"]))
                    hit=str(data["key"])==key
            except (OSError,ValueError,KeyError,EOFError,BadZipFile):
                pass
        if not hit:
            f,s,z,warnings,profile=compute(study,jobs[key])
            network.analyze(f,s,z)
            if key!=signature(study,jobs[key],build):
                raise ValueError("A source changed during the study.")
            with tempfile.NamedTemporaryFile(dir=cache,delete=False) as handle:
                np.savez_compressed(handle,key=key,f=f,s=s,z=z,extra=json.dumps([warnings,profile]))
            Path(handle.name).replace(dest)
        return f,s,z,warnings,profile,hit,perf_counter()-start

    with ThreadPoolExecutor(max_workers=workers) as pool:
        jobs_done=dict(zip(jobs,pool.map(work,jobs)))
    results={}
    curves={}
    grid=None
    reference=None
    with (out/"variants.csv").open("w",newline="",encoding="utf8") as stream:
        writer=csv.writer(stream)
        writer.writerow(["name","parent","sha256","settings_json","worst_IL_dB","min_RL_dB","peak_Scd21_dB"])
        for item in spec["variants"]:
            name=item["name"]
            key=ids[name]
            f,s,z,warnings,profile,hit,elapsed=jobs_done[key]
            if grid is None:
                grid=f
                reference=z
            if not np.array_equal(grid,f) or reference!=z:
                raise ValueError("Use identical grids and reference impedances.")
            summary,curves[name],_=network.analyze(f,s,z,spec.get("rate_mtps",6400))
            summary["warnings"].extend(warnings)
            results[name]=dict(parent=item.get("parent"),key=key,cache_hit=hit,seconds=elapsed,
                               mesh=profile,metrics=summary)
            writer.writerow([name,item.get("parent"),key,json.dumps(designs[name],sort_keys=True),
                             summary["worst_insertion_loss_dB"],summary["min_return_loss_dB"],summary["peak_Scd21_dB"]])
            network.write(cache/(key+".s4p"),f,s,z)
    summary=dict(variants=len(designs),unique_solves=len(jobs),
                 cached=sum(int(v[-2]) for v in jobs_done.values()),results=results,
                 warnings=["Only identical inputs reuse a solve. Selection leaves unused ports matched."])
    charts=[]
    for metric in ("insertion_loss_dB","return_loss_near_dB","return_loss_far_dB","Scd21_dB","group_delay_ps"):
        for j in range(0,len(designs),8):
            charts.append(dict(name=metric,x=grid/1e9,xunit="GHz",yunit=metric.split("_")[-1],
                               lines={name:curves[name][metric] for name in list(designs)[j:j+8]}))
    report.render(out/"report.html","Channel variants",summary,charts)
    return summary
