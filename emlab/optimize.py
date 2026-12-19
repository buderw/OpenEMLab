"""Constrained active sampling of a discrete, manufacturable design grid."""
import csv
import json
import math
import re
from copy import deepcopy
from itertools import product
from time import perf_counter

import numpy as np
from scipy.linalg import solve_triangular
from scipy.spatial.distance import cdist
from scipy.special import ndtr

from . import experiment, report


def _kernel(a, b, length):
    distance = math.sqrt(3)*cdist(a,b)/length
    return (1+distance)*np.exp(-distance)


def predict(train, metrics, query, length):
    """Independent standardized outputs, common Matérn 3/2 correlation."""
    center = metrics.mean(axis=0)
    scale = metrics.std(axis=0)
    scale = np.where(scale>0,scale,np.maximum(1,abs(center))*1e-8)
    L = np.linalg.cholesky(_kernel(train,train,length)+np.eye(len(train))*1e-9)
    weights = solve_triangular(L,_kernel(train,query,length),lower=True)
    y = solve_triangular(L,(metrics-center)/scale,lower=True)
    mean = center+(weights.T@y)*scale
    std = np.sqrt(np.maximum(1e-14,1-np.sum(weights**2,axis=0)))[:,None]*scale
    return mean,std


def _choose(x, evaluated, y, bounds, objective, initial, length):
    pool = np.setdiff1d(np.arange(len(x)),evaluated)
    if not evaluated:
        return int(np.argmin(np.sum((x-.5)**2,axis=1))), None
    if len(evaluated)<initial:
        return int(pool[cdist(x[pool],x[evaluated]).min(axis=1).argmax()]), None
    mean,std = predict(x[evaluated],y,x[pool],length)
    low,high = bounds.T
    feasible = np.all((y>=low)&(y<=high),axis=1)
    probability = np.prod(ndtr((high-mean)/std)-ndtr((low-mean)/std),axis=1)
    if feasible.any():
        gain = y[feasible,objective].min()-mean[:,objective]
        z = gain/std[:,objective]
        expected = gain*ndtr(z)+std[:,objective]*np.exp(-z*z/2)/np.sqrt(2*np.pi)
        acquisition = probability*np.maximum(expected,0)
    else:
        acquisition = probability
    if np.ptp(acquisition)<1e-15:
        acquisition = std[:,objective]
    i = int(acquisition.argmax())
    return int(pool[i]), dict(mean=mean[i].tolist(),sigma=std[i].tolist(),feasibility=float(probability[i]))


def solve(spec,out=None):
    studies = spec["studies"]
    variables = spec["variables"]
    limits = spec["metrics"]
    keys = list(limits)
    if not (1<=len(studies)<=8 and 1<=len(variables)<=10 and 1<=len(keys)<=16):
        raise ValueError("Use 1..8 studies, 1..10 variables and 1..16 metrics")
    if not all(re.fullmatch(r"[A-Za-z_][A-Za-z0-9_]*",k) for k in [*studies,*variables]):
        raise ValueError("Use identifier names for studies and variables")
    if not all(re.fullmatch(r"[A-Za-z_][A-Za-z0-9_.]*",k) and k.split(".")[0] in studies for k in keys):
        raise ValueError("Prefix numeric metrics with a study name")
    bounds = []
    for k,v in limits.items():
        if set(v)-{"min","max"}:
            raise ValueError("Specify min or max limits")
        lo = experiment.quantity(v["min"],k) if "min" in v else -math.inf
        hi = experiment.quantity(v["max"],k) if "max" in v else math.inf
        if hi<lo:
            raise ValueError("Reversed constraint")
        bounds.append([lo,hi])
    bounds = np.asarray(bounds)
    objective = keys.index(spec["minimize"])
    base = {k:v["base"] for k,v in studies.items()}
    seen = set()
    axes = []
    for name,var in variables.items():
        paths = var["paths"]
        if not isinstance(paths,list) or not paths:
            raise ValueError("Bind each variable to at least one numeric input")
        for path in paths:
            if path in seen:
                raise ValueError("Input bound to multiple variables")
            seen.add(path)
            experiment.access(base,path)
        axis = [experiment.quantity(v,name) for v in var["values"]]
        if len(set(axis))!=len(axis) or len(axis)<2:
            raise ValueError("Each variable needs distinct candidate values")
        axes.append(axis)
    total = math.prod(map(len,axes))
    budget = spec["budget"]
    initial = spec.get("initial",min(budget,2*len(axes)+1))
    length = float(spec.get("length_scale",.45))
    if (type(budget)!=int or type(initial)!=int or not 2<=initial<=budget<=min(128,total)
            or total>20000 or not .01<=length<=10):
        raise ValueError("Use 2..128 evaluations on at most 20000 candidates, with a valid initial count and length scale")
    grid = list(product(*axes))
    x = np.array(grid,float)
    x = (x-x.min(axis=0))/np.ptp(x,axis=0)
    history,chosen,values = [],[],[]
    warnings = set()
    log = out/"solver.jsonl" if out else None
    if log:
        log.write_text("",encoding="utf8")
    def record(**message):
        if log:
            with log.open("a",encoding="utf8") as stream:
                stream.write(json.dumps(message,allow_nan=False)+"\n")

    def settings_at(index):
        settings = deepcopy(base)
        for var,value in zip(variables.values(),grid[index]):
            for path in var["paths"]:
                experiment.access(settings,path,value)
        return settings

    for step in range(1,budget+1):
        index,prediction = _choose(x,chosen,np.asarray(values),bounds,objective,initial,length)
        settings = settings_at(index)
        params = dict(zip(variables,grid[index]))
        results = {}
        for name,cfg in studies.items():
            start = perf_counter()
            try:
                results[name] = experiment.evaluate(cfg["study"],settings[name],cfg.get("rate_mtps",6400),out)
            except Exception as exc:
                record(step=step,study=name,parameters=params,error=str(exc))
                raise
            notes = results[name].get("warnings",[])
            warnings.update(notes)
            record(step=step,study=name,parameters=params,seconds=perf_counter()-start,warnings=notes)
        row = [float(experiment.access(results,k)) for k in keys]
        passed = all(a<=v<=b for v,(a,b) in zip(row,bounds))
        chosen.append(index)
        values.append(row)
        history.append(dict(step=step,parameters=params,metrics=dict(zip(keys,row)),passed=passed,
                            forecast=prediction))
    allowed = [i for i,r in enumerate(history) if r["passed"]]
    best = min(allowed,key=lambda i:values[i][objective]) if allowed else None
    if best is None:
        warnings.add("No evaluated design satisfies all limits.")
    result = dict(headline=f"{len(allowed)} feasible designs in {budget} trials",candidates=total,evaluations=budget,
                  feasible=len(allowed),metric_order=keys,history=history,best=history[best] if best is not None else None,
                  warnings=sorted(warnings)+["Only evaluated candidates can win. Forecast uncertainty is model-based."])
    if budget>initial:
        delta = np.array(values[initial:])-np.array([r["forecast"]["mean"] for r in history[initial:]])
        result["forecast_rmse"] = dict(zip(keys,np.sqrt((delta**2).mean(axis=0)).tolist()))
    if out:
        selected = {} if best is None else settings_at(chosen[best])
        (out/"selected.json").write_text(json.dumps(selected,indent=2,allow_nan=False),encoding="utf8")
        with (out/"cases.csv").open("w",newline="",encoding="utf8") as stream:
            w=csv.writer(stream)
            w.writerow(["step",*variables,*keys,"passed"])
            for row in history:
                w.writerow([row["step"],*row["parameters"].values(),*row["metrics"].values(),row["passed"]])
        charts = []
        for j,k in enumerate(keys):
            lines={"Evaluated":[r["metrics"][k] for r in history]}
            lines.update({label:[experiment.quantity(v,k)]*budget for label,v in limits[k].items()})
            charts.append(dict(name=k,x=list(range(1,budget+1)),xunit="trial",yunit=k.split("_")[-1],lines=lines))
        report.render(out/"report.html","Constrained design search",result,charts)
    return result
