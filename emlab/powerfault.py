"""Power-tree engineering changes and single-fault impact screening."""
from copy import deepcopy
import csv
from pathlib import Path

from . import powerchain,report


def _patch(model,changes):
    updated=deepcopy(model)
    stages={s["name"]:s for p in updated["packages"] for s in p["stages"]}
    log=[]
    for change in changes:
        key=change["stage"]
        if key not in stages:
            raise ValueError("Unknown stage.")
        field=change["field"]
        if field=="r_ohm":
            candidates=updated["layout"][key]["branches"]
        elif field=="current_A":
            candidates=stages[key].get("loads",[])
        elif field in ("efficiency","dropout_V","idle_A"):
            candidates=[stages[key]]
        else:
            raise ValueError("Unsupported revision field.")
        targets=[r for r in candidates if r["name"]==change["item"]]
        if len(targets)!=1 or field not in targets[0]:
            raise ValueError("Unknown item or field.")
        target=targets[0]
        if target[field]!=change["before"]:
            raise ValueError("Stale revision value for "+change["item"])
        target[field]=change["after"]
        log.append(deepcopy(change))
    return updated,log


def solve(spec,out=None):
    base=spec["tree"]
    baseline=powerchain.solve(base)
    revised,log=_patch(base,spec.get("changes",[]))
    _,stages,_,children,order=powerchain._prepare(revised)
    faults=spec["faults"]
    if not 1<=len(faults)<=64:
        raise ValueError("Use 1 to 64 faults.")
    loads={(k,l["name"]) for k in order for l in stages[k].get("loads",[])}
    if not loads:
        raise ValueError("At least one load required.")
    rows=[]
    cases=[]
    warnings=list(baseline["warnings"])
    def record(name,solution,down):
        failed=[]
        for k,item in sorted(loads):
            val=solution["rails"][k]["loads"][item] if k not in down and solution else None
            state=("unpowered" if k in down else "unresolved" if val is None else
                   "outside_limits" if val["outside_limits"] else "within_limits")
            if state!="within_limits":
                failed.append([k,item])
            v=val["voltage_V"] if val else None
            nominal=baseline["rails"][k]["loads"][item]["voltage_V"]
            rows.append(dict(case=name,stage=k,load=item,state=state,voltage_V=v,
                             change_V=None if v is None else v-nominal))
        cases.append(dict(name=name,flagged=failed,loss_W=solution["distribution_loss_W"] if solution else None,
                          violations=solution["violations"] if solution else None))
    record("baseline",baseline,set())
    active=powerchain.solve(revised)
    record("revision",active,set())
    for fault in faults:
        name=fault["name"]
        key=fault["stage"]
        if (not isinstance(name,str) or not name.strip() or key not in stages
                or any(c["name"]==name for c in cases)):
            raise ValueError("Expected unique case and known stage.")
        if fault["kind"]=="outage":
            down={key}
            for node in order:
                if node in down:
                    down.update(children[node])
            # Downstream loss follows the dependency graph. Other voltages
            # are unknown because unloading the tree can change regulation.
            record(name,None,down)
        elif fault["kind"]=="resistance":
            if fault["after"]<=fault["before"]:
                raise ValueError("Fault resistance must increase.")
            changed,_=_patch(revised,[dict(fault,field="r_ohm")])
            try:
                run=powerchain.solve(changed)
            except ValueError as exc:
                warnings.append(name+" unresolved - "+str(exc))
                run=None
            record(name,run,set())
        else:
            raise ValueError("Unknown fault type.")
    warnings.append("Outages propagate through supply dependencies only. Unresolved loads require review. No protection timing, backfeed or functional safety certification.")
    count=sum(row["state"] in ("unpowered","outside_limits") for row in rows[2*len(loads):])
    result=dict(headline=f"{count} fault-load pairs unpowered or outside limits",affected=count,
                unresolved=sum(r["state"]=="unresolved" for r in rows),
                loss_change_W=active["distribution_loss_W"]-baseline["distribution_loss_W"],
                change_log=log,cases=cases,loads=rows,warnings=warnings,assumptions=spec)
    if out:
        out=Path(out)
        out.mkdir(parents=True,exist_ok=True)
        with (out/"effects.csv").open("w",newline="",encoding="utf8") as stream:
            writer=csv.DictWriter(stream,fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
        report.render(out/"report.html","Power-tree revisions and faults",result,[
            dict(name="Loads requiring review including unresolved",x=list(range(len(cases))),xunit="case",
                 yunit="loads",lines={"Count":[len(c["flagged"]) for c in cases]})])
    return result
