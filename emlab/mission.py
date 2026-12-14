"""Implicit coupling of a fixed-current rail to an extracted package heat network."""
import csv
from copy import deepcopy
from pathlib import Path
import math
from . import heatnet,package,rails,report
from .board import _positive


def solve(spec,out=None):
    assembly=spec["package"]
    if "modes" in assembly or "dt_s" in assembly:
        raise ValueError("Assign time and loads only through the mission profile.")
    dt=_positive(spec["dt_s"],"dt_s")
    net,weights,_,_,_=package.extract(dict(assembly,modes=[]))
    rail=deepcopy(spec["rail"])
    loads=rail["loads"]
    if any("range_A" in x for x in loads) or any(len(r.get("sense_candidates",[]))>1 for r in rail["regulators"]):
        raise ValueError("Use a fixed sensing configuration and explicit currents.")
    parts=rail["branches"]+loads
    locations=spec["layers"]
    if len({x["name"] for x in parts})!=len(parts) or set(locations)!={x["name"] for x in parts}:
        raise ValueError("Map every branch and load to exactly one layer with a unique name.")
    if not set(locations.values())<=weights.keys():
        raise ValueError("Unknown package layer.")
    with Path(spec["profile"]["file"]).open(encoding="utf-8-sig",newline="") as stream:
        profile=csv.DictReader(stream)
        headers=["duration_s",*[x["name"] for x in loads]]
        if profile.fieldnames!=headers:
            raise ValueError("Use duration_s and each load name in the declared order.")
        steps=[]
        for row in profile:
            if None in row:
                raise ValueError("Unexpected current column.")
            duration=_positive(float(row["duration_s"]),"duration_s")
            count=math.ceil(duration/dt)
            if len(steps)+count>1000:
                raise ValueError("Limit mission to 1000 time steps.")
            steps.extend([(duration/count,row)]*count)
    if len(steps)<2:
        raise ValueError("Provide two or more time steps.")
    old=dict.fromkeys(net["nodes"],float(net["ambient_C"]))
    def average(layer,temps):
        return sum(temps[n]*w for n,w in weights[layer].items())
    elapsed=0.
    rows=[]
    energy=0.
    peak=net["ambient_C"]
    violations=0
    max_balance=0.
    for h,row in steps:
        for load in loads:
            load["current_A"]=float(row[load["name"]])
        for name,node in net["nodes"].items():
            node["initial_C"]=old[name]
        guess=old
        for iteration in range(1,31):
            for item in rail["branches"]:
                if "table_C_ohm" in item:
                    item["temperature_C"]=average(locations[item["name"]],guess)
            dc=rails.solve({"rails":[rail]})
            state=dc["rails"][rail["name"]]
            heat=dict.fromkeys(old,0.)
            for obj in [*state["loads"].values(),*state["branches"].values()]:
                if obj["power_W"]<0:
                    raise ValueError("Power-producing loads require a different thermal model.")
            for group in ("loads","branches"):
                for name,item in state[group].items():
                    for k,w in weights[locations[name]].items():
                        heat[k]+=w*item["power_W"]
            mode=dict(name="step",duration_s=h,power_W=heat)
            thermal=heatnet.solve(dict(net,dt_s=h,modes=[mode]))
            temp=thermal["modes"]["step"]["final_C"]
            residual=max(abs(temp[k]-guess[k]) for k in old)
            if residual<1e-5:
                break
            guess=temp
        else:
            raise ValueError("No thermal fixed point at this time step.")
        stored=sum(node["capacity_J_K"]*(temp[k]-old[k])/h for k,node in net["nodes"].items())
        removed=sum((temp[k]-net["ambient_C"])/node["ambient_K_W"] for k,node in net["nodes"].items() if "ambient_K_W" in node)
        balance=max(abs(state["source_W"]-sum(heat.values())),abs(sum(heat.values())-stored-removed))
        if balance>1e-6*max(1.,state["source_W"]):
            raise ValueError("Source, storage and cooling balance failed.")
        max_balance=max(balance,max_balance)
        elapsed+=h
        energy+=state["source_W"]*h
        peak=max(peak,max(temp.values()))
        violations+=int(bool(dc["violations"] or thermal["exceeded_limits"]))
        rows.append(dict(time_s=elapsed,source_W=state["source_W"],loss_W=state["total_loss_W"],
                         stored_W=stored,removed_W=removed,min_load_V=dc["min_load_V"],
                         peak_C=max(temp.values()),iterations=iteration,residual_K=residual,
                         **{f"T{i+1}_C":average(name,temp) for i,name in enumerate(weights)},
                         **{f"V{i+1}_V":val["voltage_V"] for i,val in enumerate(state["loads"].values())}))
        old=temp
    result=dict(peak_C=peak,min_load_V=min(row["min_load_V"] for row in rows),energy_J=energy,
                time_steps=len(rows),violation_steps=violations,layer_order=list(weights),load_order=headers[1:],
                max_balance_error_W=max_balance,final_C=old,
                warnings=["Fixed current per interval. All delivered load power and passive losses become heat. Layer averages drive tabulated resistances. No converter losses or spatial current redistribution within a branch."])
    if out is not None:
        out=Path(out)
        with (out/"transient.csv").open("w",newline="") as stream:
            writer=csv.DictWriter(stream,fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
        charts=[]
        for title,unit,keys in [("Peak temperature","deg C",["peak_C"]),("Minimum sink voltage","V",["min_load_V"]),
                                ("Power balance","W",["source_W","stored_W","removed_W"]),("Passive loss","W",["loss_W"])]:
            charts.append(dict(name=title,x=[r["time_s"] for r in rows],xunit="s",yunit=unit,lines={key:[r[key] for r in rows] for key in keys}))
        report.render(out/"report.html","Transient package and rail",result,charts)
    return result
