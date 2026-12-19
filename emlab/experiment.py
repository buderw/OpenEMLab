"""Reproducible design grids, table-driven cases and Monte Carlo tolerances."""
import csv
from copy import deepcopy
from importlib import import_module
from itertools import product
import math
from pathlib import Path
import re
import numpy as np
from . import network, report


_UNITS=(dict(mm=1,um=.001,mil=.0254,m=1000),dict(Hz=1,kHz=1e3,MHz=1e6,GHz=1e9),
        dict(A=1,mA=.001),dict(V=1,mV=.001),dict(ohm=1,mohm=.001),
        dict(s=1,ns=1e-9,ps=1e-12),dict(F=1,uF=1e-6,nF=1e-9,pF=1e-12),dict(H=1,nH=1e-9,pH=1e-12))


def quantity(value,path):
    if isinstance(value,str):
        parts=value.split()
        if len(parts)==2:
            unit=path.rsplit("_",1)[-1]
            unit={"hz":"Hz","f":"F","h":"H"}.get(unit,unit)
            for group in _UNITS:
                if unit in group and parts[1] in group:
                    value=float(parts[0])*group[parts[1]]/group[unit]
                    break
            else:
                raise ValueError(f"Incompatible units for {path}")
        else:
            value=float(value)
    if type(value) not in (int,float) or not math.isfinite(value):
        raise ValueError(f"Expected finite numeric value for {path}")
    return value


def access(obj,path,value=None):
    for i,part in enumerate(path.split(".")):
        key=int(part) if isinstance(obj,list) and part.isdigit() else part
        try:
            old=obj[key]
        except (KeyError,TypeError,IndexError) as exc:
            raise ValueError("Unknown parameter or metric "+path) from exc
        if i==path.count("."):
            if type(old) not in (float,int) or not math.isfinite(old):
                raise ValueError("Only finite numeric leaves are supported: "+path)
            if value is not None:
                obj[key]=value
            return old
        obj=old


def cases(spec):
    modes=set(spec)&{"grid","monte_carlo","table"}
    if len(modes)!=1:
        raise ValueError("Select one of grid, monte_carlo or table.")
    mode=modes.pop()
    cfg=spec[mode]
    if mode=="table":
        with Path(cfg["file"]).open(encoding="utf-8-sig",newline="") as stream:
            reader=csv.DictReader(stream)
            fields=reader.fieldnames or []
            if len(set(fields))!=len(fields):
                raise ValueError("Duplicate table headers.")
            data=[]
            for row in reader:
                if len(data)>=256 or None in row:
                    raise ValueError("Too many cases or extra table columns.")
                data.append({k:quantity(v,k) for k,v in row.items()})
    elif mode=="grid":
        if not cfg or not all(isinstance(v,list) and v for v in cfg.values()) or math.prod(map(len,cfg.values()))>256:
            raise ValueError("Use a nonempty grid up to 256 points.")
        data=[{k:quantity(v,k) for k,v in zip(cfg,row)} for row in product(*cfg.values())]
    else:
        n=cfg["samples"]
        if type(n)!=int or not 2<=n<=256:
            raise ValueError("Use 2 to 256 samples.")
        if type(cfg["seed"])!=int or cfg["seed"]<0:
            raise ValueError("Use a nonnegative integer seed.")
        rng=np.random.default_rng(cfg["seed"])
        data=[{} for _ in range(n)]
        for k,d in sorted(cfg["variables"].items()):
            if set(d)=={"low","high"}:
                vals=rng.uniform(quantity(d["low"],k),quantity(d["high"],k),n)
            elif set(d)=={"mean","sigma"}:
                vals=rng.normal(quantity(d["mean"],k),quantity(d["sigma"],k),n)
            else:
                raise ValueError("Specify low/high or mean/sigma.")
            for row,v in zip(data,vals):
                row[k]=quantity(float(v),k)
    if len(data)<2 or not data[0]:
        raise ValueError("At least two parameter cases required.")
    return data


def evaluate(kind,settings,rate,out):
    if kind in ("pair","route","cascade","pair3d","cutout"):
        if kind=="route":
            from .routes import extract
            settings=extract(settings)
            kind="pair"
        model=import_module("emlab."+kind).solve(settings)
        s=np.array(model["s_real"])+1j*np.array(model["s_imag"])
        result=network.analyze(model["frequency_hz"],s,model["z0_ohm"],rate)[0]
        for key in ("impedance_diff_ohm","impedance_common_ohm","delay_diff_s"):
            if key in model:
                result[key]=model[key]
        result["warnings"].extend(model.get("warnings",[]))
        return result
    if kind=="timing":
        from .timing import evaluate as timing
        return timing(settings)[0]
    if kind in ("dc","board","pdn","solid","rails","heatnet","enclosure","airflow","vibration",
                "assembly3d","charging","rfscene","rom","electromotor","foil","package3d","flex","heatcontrol","planarfilter","scatter","wavecell","cosim","harmonic","busbar","magnetics","powerchain","fieldwire","thermobow","warpage","rfarray","cable","weave","statistical","interposer","diegrid"):
        engine=import_module("emlab."+kind)
        return engine.solve(settings)
    raise ValueError("Unsupported experiment study")


def fit(inputs,outputs):
    # Standardization keeps units with disparate scales from dominating the fit.
    x=np.asarray(inputs,float)
    scale=x.std(axis=0)
    if np.any(scale==0):
        return None
    z=(x-x.mean(axis=0))/scale
    i,j=np.triu_indices(x.shape[1])
    matrix=np.column_stack((np.ones(len(x)),z,z[:,i]*z[:,j]))
    if len(x)<=matrix.shape[1] or np.linalg.matrix_rank(matrix)<matrix.shape[1]:
        return None
    weights=np.linalg.lstsq(matrix,outputs,rcond=None)[0]
    predicted=matrix@weights
    return dict(center=x.mean(axis=0).tolist(),scale=scale.tolist(),coefficients=weights.tolist(),
                predicted=predicted.tolist(),rmse=float(np.sqrt(np.mean((predicted-outputs)**2))))


def solve(spec,out,objective=None):
    out=Path(out)
    rows=cases(spec)
    metrics=spec["metrics"]
    if not metrics or len(metrics)>16 or len(rows[0])>16:
        raise ValueError("Use 1..16 variables and metrics.")
    names=list(rows[0])+list(metrics)
    if any(not re.fullmatch(r"[a-zA-Z_][a-zA-Z_0-9.]*",k) for k in names):
        raise ValueError("Invalid parameter or metric name.")
    for key,bounds in metrics.items():
        if set(bounds)-{"min","max"} or any(type(v) not in (int,float) or not math.isfinite(v) for v in bounds.values()) or bounds.get("min",-math.inf)>bounds.get("max",math.inf):
            raise ValueError("Invalid limits for "+key)
    values=[]
    warnings=[]
    scores=[]
    for i,row in enumerate(rows,1):
        settings=deepcopy(spec["base"])
        for k,v in row.items():
            access(settings,k,v)
        try:
            result=evaluate(spec["study"],settings,spec.get("rate_mtps",6400),out/"cases"/str(i))
            values.append([float(access(result,k)) for k in metrics])
            if objective is not None:
                scores.append(quantity(float(objective(result)),"objective"))
        except (ValueError,KeyError,TypeError) as exc:
            raise ValueError(f"Case {i} failed: {exc}") from exc
        warnings.extend(result.get("warnings",[]))
    passed=[all(b.get("min",-math.inf)<=v<=b.get("max",math.inf) for v,b in zip(line,metrics.values())) for line in values]
    summary=dict(cases=len(rows),passing=sum(passed),pass_percent=100*sum(passed)/len(rows),
                 warnings=list(dict.fromkeys(warnings)),variables=list(rows[0]),metrics={},limits=metrics)
    if "monte_carlo" in spec:
        summary["seed"]=spec["monte_carlo"]["seed"]
        summary["warnings"].append("Independent draws only. Sample pass fraction has sampling uncertainty.")
    else:
        summary["warnings"].append("Grid and table pass fractions do not estimate production yield.")
    if objective is None and "minimize" in spec:
        scores=np.array(values)[:,list(metrics).index(spec["minimize"])].tolist()
    if scores:
        allowed=[i for i,p in enumerate(passed) if p]
        if allowed:
            best=min(allowed,key=scores.__getitem__)
            summary["best"]=dict(case=best+1,score=scores[best],parameters=rows[best])
        else:
            summary["warnings"].append("No feasible design in this sample.")
    with (out/"cases.csv").open("w",newline="",encoding="utf8") as stream:
        writer=csv.writer(stream)
        writer.writerow(["case",*["input."+k for k in rows[0]],*metrics,"pass","objective"])
        for i,line in enumerate(values):
            writer.writerow([i+1,*rows[i].values(),*line,passed[i],scores[i] if scores else ""])
    charts=[]
    for k,v in zip(metrics,np.array(values).T):
        stats=dict(min=float(v.min()),max=float(v.max()),mean=float(v.mean()),std=float(v.std(ddof=1)),
                   min_case=int(v.argmin())+1,max_case=int(v.argmax())+1)
        lines={"computed":v}
        for label,bound in metrics[k].items():
            lines[label]=np.full(len(v),bound)
        fitted=fit([list(row.values()) for row in rows],v)
        if fitted:
            lines["quadratic fit"]=fitted.pop("predicted")
            stats["fit"]=fitted
        charts.append(dict(name=k,x=np.arange(1,len(rows)+1),xunit="case",yunit=k.split("_")[-1],lines=lines))
        summary["metrics"][k]=stats
    report.render(out/"report.html","Design experiments",summary,charts)
    return summary
