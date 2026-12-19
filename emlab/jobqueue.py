"""Cooperative shared-directory workers for trusted, self-contained study grids."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from copy import deepcopy
import csv
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from uuid import uuid4

from . import experiment, report

KINDS={"busbar","magnetics","heatnet","wavecell","vibration"}


def _dump(path,obj):
    tmp=path.with_name(uuid4().hex+".tmp")
    tmp.write_text(json.dumps(obj,allow_nan=False),encoding="utf8")
    tmp.replace(path)


def _read(path):
    return json.loads(path.read_text(encoding="utf8"))


def stage(spec,folder):
    """Publish a new queue only after writing every input."""
    root=Path(folder)
    if spec["study"] not in KINDS or "grid" not in spec:
        raise ValueError("Use a supported self-contained study and grid.")
    points=experiment.cases({"grid":spec["grid"]})
    if not spec["metrics"] or len(set(spec["metrics"]))!=len(spec["metrics"]) or set(spec["metrics"])&set(spec["grid"]):
        raise ValueError("Use distinct input and measurement names.")
    priority=spec.get("priority",[0]*len(points))
    if len(priority)!=len(points) or any(type(i)!=int for i in priority):
        raise ValueError("Give one integer priority per case.")
    jobs=[]
    for i,point in enumerate(points):
        settings=deepcopy(spec["settings"])
        for key,value in point.items():
            experiment.access(settings,key,value)
        jobs.append(dict(settings=settings,study=spec["study"],metrics=spec["metrics"],inputs=point))
    root.mkdir(parents=True,exist_ok=False)
    for i,job in enumerate(jobs):
        _dump(root/f"{i}.input",job)
    order=sorted(range(len(points)),key=lambda i:-priority[i])
    _dump(root/"order.json",order)


def work(folder,limit=None):
    """Claim work using atomic directory creation. Publish complete results by rename."""
    root=Path(folder)
    order=_read(root/"order.json")
    if len(order)>256 or sorted(order)!=list(range(len(order))) or any(type(i)!=int for i in order):
        raise ValueError("Invalid job manifest.")
    done=[]
    for i in order:
        if limit is not None and len(done)>=limit:
            break
        if (root/f"{i}.result").exists():
            continue
        try:
            (root/f"{i}.claim").mkdir()
        except FileExistsError:
            continue
        try:
            job=_read(root/f"{i}.input")
            if job["study"] not in KINDS:
                raise ValueError("Unsupported job type.")
            r=experiment.evaluate(job["study"],job["settings"],None,None)
            row=dict(job["inputs"])
            for key in job["metrics"]:
                row[key]=experiment.access(r,key)
            record=dict(row=row,warnings=r.get("warnings",[]))
        except Exception as exc:
            record=dict(error=f"{type(exc).__name__} {exc}")
        _dump(root/f"{i}.result",record)
        done.append(i)
    return done


def status(folder):
    root=Path(folder)
    states={}
    for i in _read(root/"order.json"):
        result=root/f"{int(i)}.result"
        if result.exists():
            states[i]="failed" if "error" in _read(result) else "complete"
        else:
            states[i]="claimed" if (root/f"{int(i)}.claim").exists() else "pending"
    return states


def collect(folder,out=None):
    root=Path(folder)
    states=status(root)
    rows=[]
    warnings=[]
    for i in sorted(states):
        if states[i]!="complete":
            error=_read(root/f"{i}.result")["error"] if states[i]=="failed" else states[i]
            raise ValueError(f"Case {i} - {error}")
        item=_read(root/f"{i}.result")
        rows.append(item["row"])
        warnings.extend(item["warnings"])
    metrics=_read(root/"0.input")["metrics"]
    result=dict(headline=f"{len(rows)} completed parameter cases",completed=len(rows),rows=rows,
                warnings=list(dict.fromkeys(warnings)))
    if out:
        out=Path(out)
        out.mkdir(exist_ok=True,parents=True)
        with (out/"cases.csv").open("w",newline="",encoding="utf8") as stream:
            writer=csv.DictWriter(stream,fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
        charts=[dict(name=k,x=list(range(len(rows))),xunit="case",yunit=k,
                     lines={k:[r[k] for r in rows]}) for k in metrics]
        report.render(out/"report.html","Parameter queue",result,charts)
    return result


def solve(spec,out=None):
    workers=spec.get("workers",2)
    if type(workers)!=int or not 1<=workers<=8:
        raise ValueError("Use one to eight workers.")
    with TemporaryDirectory() as tmp:
        folder=Path(tmp)/"queue"
        stage(spec,folder)
        with ThreadPoolExecutor(workers) as pool:
            list(pool.map(work,[folder]*workers))
        return collect(folder,out)


def main():
    p=argparse.ArgumentParser()
    p.add_argument("action",choices=["stage","work","status","collect"])
    p.add_argument("folder",type=Path)
    p.add_argument("--input",type=Path)
    p.add_argument("--out",type=Path)
    args=p.parse_args()
    if args.action=="stage":
        if not args.input:
            p.error("Use --input with stage.")
        stage(_read(args.input),args.folder)
    elif args.action=="collect":
        if not args.out:
            p.error("Use --out with collect.")
        result=collect(args.folder,args.out)
        _dump(args.out/"summary.json",result)
    else:
        print(work(args.folder) if args.action=="work" else status(args.folder))


if __name__=="__main__":
    main()
