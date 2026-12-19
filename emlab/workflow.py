"""Local simulation sessions with linked models and reusable result filters."""
import code
import csv
from copy import deepcopy
import json
import math
from pathlib import Path
import re
import numpy as np

from . import experiment, report


def _name(key):
    if not isinstance(key,str) or not re.fullmatch("[A-Za-z][A-Za-z0-9_]*",key):
        raise ValueError("Use simple identifiers for models and outputs.")
    return key


def _numeric(v):
    if type(v) not in (float,int) or not math.isfinite(v):
        raise ValueError("Expected a finite scalar.")
    return v


def _metric(results,path):
    name,_,field=path.partition(".")
    if name not in results:
        raise ValueError("Link references an unavailable model "+name)
    return experiment.access(results[name],field)


def series(rows,view):
    """Apply a reusable sequence of named transforms to a numeric result column."""
    values=np.array([_numeric(row[view["column"]]) for row in rows],float)
    for stage in view.get("filters",[]):
        if len(stage)!=1:
            raise ValueError("Use one operation per filter.")
        op,arg=next(iter(stage.items()))
        if op=="scale":
            values*=_numeric(arg)
        elif op=="offset":
            values+=_numeric(arg)
        elif op=="moving_mean" and type(arg)==int and 1<=arg<=len(values):
            sums=np.r_[0.,np.cumsum(values)]
            end=np.arange(1,len(sums))
            start=np.maximum(end-arg,0)
            values=(sums[end]-sums[start])/(end-start)
        elif op=="difference_from" and type(arg)==int and 0<=arg<len(values):
            values-=values[arg]
        else:
            raise ValueError("Invalid result filter.")
        if not np.isfinite(values).all():
            raise ValueError("Nonfinite filter output.")
    return values


class Session:
    """A reusable Python-owned model registry and run history."""
    def __init__(self):
        self._models={}
        self.history=[]
        self.closed=False

    def _check(self):
        if self.closed:
            raise RuntimeError("Session is closed.")

    def register(self,name,solver):
        self._check()
        if _name(name) in self._models or not callable(solver):
            raise ValueError("Register a unique callable.")
        self._models[name]=solver

    def run(self,spec,out=None):
        self._check()
        result=_run(spec,self._models,out)
        self.history.append(deepcopy(result))
        return result

    def save(self,path):
        self._check()
        Path(path).write_text(json.dumps(dict(version=1,history=self.history),allow_nan=False),encoding="utf8")

    @classmethod
    def resume(cls,path):
        data=json.loads(Path(path).read_text(encoding="utf8"))
        if data.get("version")!=1 or not isinstance(data.get("history"),list):
            raise ValueError("Invalid session history.")
        session=cls()
        session.history=data["history"]
        return session

    def close(self):
        self._models.clear()
        self.closed=True

    def __enter__(self):
        self._check()
        return self

    def __exit__(self,*args):
        self.close()


def _run(spec,models,out):
    steps=spec["steps"]
    if not 1<=len(steps)<=24 or len({_name(s["name"]) for s in steps})!=len(steps):
        raise ValueError("Use 1 to 24 uniquely named steps.")
    sweep=spec["sweep"]
    points=sweep["values"]
    if not 2<=len(points)<=256 or any(_numeric(a)>=_numeric(b) for a,b in zip(points,points[1:])):
        raise ValueError("Use 2 to 256 increasing points.")
    target,_,field=sweep["target"].partition(".")
    if target not in {s["name"] for s in steps}:
        raise ValueError("Missing sweep target.")
    rows=[]
    warnings=[]
    for value in points:
        results={}
        for step in steps:
            name=step["name"]
            settings=deepcopy(step["settings"])
            links=step.get("links",{})
            if name==target:
                if field in links:
                    raise ValueError("Sweep target also linked.")
                experiment.access(settings,field,value)
            for path,link in links.items():
                v=_metric(results,link["from"])*_numeric(link.get("scale",1))+_numeric(link.get("offset",0))
                experiment.access(settings,path,_numeric(v))
            kind=step["study"]
            if kind in models:
                r=models[kind](settings)
            else:
                r=experiment.evaluate(kind,settings,step.get("rate"),None)
            results[name]=r
            for message in r.get("warnings",[]):
                warning=name+" - "+message
                if warning not in warnings:
                    warnings.append(warning)
        row={"point":value}
        for label,path in spec["outputs"].items():
            if _name(label)=="point":
                raise ValueError("Reserved output name.")
            row[label]=_metric(results,path)
        rows.append(row)
    if not spec["outputs"]:
        raise ValueError("Select at least one output.")
    charts=[]
    for view in spec.get("views",[]):
        values=series(rows,view)
        label=_name(view["name"])
        if label in rows[0]:
            raise ValueError("View name conflicts with a result.")
        for row,v in zip(rows,values):
            row[label]=float(v)
        charts.append(dict(name=label,x=points,xunit=sweep["unit"],yunit=view["unit"],lines={label:values}))
    result=dict(headline=f"{len(steps)} models across {len(points)} settings",cases=len(points),
                rows=rows,warnings=warnings,assumptions=spec)
    if out:
        folder=Path(out)
        folder.mkdir(parents=True,exist_ok=True)
        with (folder/"cases.csv").open("w",newline="",encoding="utf8") as stream:
            writer=csv.DictWriter(stream,fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
        report.render(folder/"report.html","Linked model sweep",result,charts)
    return result


def solve(spec,out=None):
    with Session() as session:
        return session.run(spec,out)


if __name__=="__main__":
    # Local terminal only. No workbench endpoint evaluates Python.
    with Session() as session:
        code.interact("OpenEMLab local console. Use session.run(spec).",
                      local=dict(session=session,Session=Session,series=series,json=json,Path=Path))
