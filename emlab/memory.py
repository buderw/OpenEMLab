"""Explicit rank, lane and CA timing with independent write and read training."""
import csv
import math
from pathlib import Path

import numpy as np

from . import report, timing


def _num(obj,key,default=None,positive=False):
    value=obj.get(key,default)
    if type(value) not in (int,float) or not math.isfinite(value) or (positive and value<=0):
        raise ValueError(f"Invalid {key}")
    return float(value)


def _name(value):
    if not isinstance(value,str) or not value.strip() or value.lstrip().startswith(("=","@","+","-")):
        raise ValueError("Expected a nonempty signal or group name.")
    return value


def _edge(path,ui,rise,spui,warnings):
    wave,est=timing.response(path,np.array([1,0]),ui,rise,spui,warnings,{})
    return timing.crossing(wave,est,ui/spui,spui)


def _path(path,loads,reverse,warnings):
    if not isinstance(path,dict) or set(path)-{"file","mode","order","z0_ohm","delay_ps","fall_ps"}:
        raise ValueError("Paths accept file, mode, order, z0_ohm, delay_ps and fall_ps.")
    if path.get("mode","differential") not in ("positive","negative","differential"):
        raise ValueError("Select a through path.")
    entry=dict(path,delay_ps=_num(path,"delay_ps",0),reverse=reverse)
    if "file" not in path:
        if "delay_ps" not in path:
            raise ValueError("Each signal requires a channel file or flight time.")
        warnings.add("Delay-only paths ignore driver and termination values.")
    if set(loads)!={"source_ohm","load_ohm"}:
        raise ValueError("Each termination requires source_ohm and load_ohm.")
    for key in loads:
        entry[key]=_num(loads,key,positive=True)
    return entry


def _options(state):
    result={k:state[k] for k in ("setup_ps","hold_ps","uncertainty_ps","min_abs_level") if k in state}
    result["rise_ps"]=_num(state,"rise_ps",positive=True)
    return result


def _level(error,config):
    taps,offsets=timing._taps(config["axis"])
    tolerance=_num(config,"tolerance_ps",positive=True)
    choice=np.lexsort((abs(taps),abs(error+offsets)))[0]
    residual=float(error+offsets[choice])
    return dict(initial_error_ps=float(error),tap=int(taps[choice]),adjust_ps=float(offsets[choice]),
                residual_ps=residual,margin_ps=tolerance-abs(residual),passed=bool(abs(residual)<=tolerance))


def solve(spec,out=None):
    rate=_num(spec,"rate_mtps",positive=True)
    ui=1e6/rate
    cycle_count=spec["command_cycles"]
    if type(cycle_count)!=int or cycle_count not in (1,2):
        raise ValueError("Choose command_cycles 1 or 2.")
    spui=spec.get("samples_per_ui",128)
    order=spec.get("prbs_order",7)
    if type(spui)!=int or not 32<=spui<=512 or type(order)!=int or not 5<=order<=11:
        raise ValueError("Use 32..512 samples per UI and PRBS order 5..11.")
    base=dict(samples_per_ui=spui,prbs_order=order)
    warnings={"Static per-state resistive terminations, periodic patterns and independent rank paths. No burst, turnaround or protocol compliance checks."}
    groups=[]
    charts=[]
    rows=[]
    ranks=spec["ranks"]
    if not isinstance(ranks,dict) or not 1<=len(ranks)<=8:
        raise ValueError("Specify one to eight named ranks.")

    def record(rank,lane,direction,settings,loads,level=None):
        result,_=timing.evaluate(settings)
        warnings.update(result["warnings"])
        sweep=result.pop("phase_sweep")
        name=f"{rank} / {lane} / {direction}"
        charts.append(dict(name=name+" - timing margin",x=sweep["offset_ps"],xunit="ps",yunit="ps",
                           lines={"worst":sweep["margin_ps"],"required":[0]*len(sweep["offset_ps"])}))
        margins=[]
        for signal,data in result["data"].items():
            margin=min(data["setup_margin_ps"],data["hold_margin_ps"])
            margins.append(margin)
            rows.append([rank,lane,direction,signal,data["delay_ps"],data["sample_ps"],
                         data["setup_margin_ps"],data["hold_margin_ps"],data["within_budget"]])
        if level is not None:
            margins.append(level["margin_ps"])
            rows.append([rank,lane,"level","DQS",result["strobe_delay_ps"],"",
                         level["margin_ps"],level["margin_ps"],level["passed"]])
        groups.append(dict(rank=rank,lane=lane,direction=direction,terminations=loads,
                           worst_margin_ps=min(margins),passed=result["within_budget"] and min(margins)>=0,
                           leveling=level,timing=result))

    for rank,topology in ranks.items():
        _name(rank)
        loads=topology.get("terminations",spec["terminations"])
        if set(loads)!={"read","write","command"}:
            raise ValueError("Configure read, write and command termination states.")
        command=spec["command"]
        clock=_path(topology["clock"],loads["command"]["clock"],False,warnings)
        ck=_edge(clock,ui,_num(command,"clock_rise_ps",positive=True),spui,warnings)
        # Preserve the physical CK rate for both 1T and 2T. Timing.evaluate
        # uses a synthetic edge whose arrival is the measured CK crossing.
        lead=_num(command,"lead_ui",cycle_count)
        if not 0<=lead<=2*cycle_count:
            raise ValueError("CA launch lead must fit the command interval.")
        ca={_name(k):_path(v,loads["command"]["ca"],False,warnings) for k,v in topology["ca"].items()}
        for path in ca.values():
            path["delay_ps"]-=lead*ui
        settings=dict(base,**_options(command),rate_mtps=rate/(2*cycle_count),
                      strobe={"delay_ps":ck},data=ca,sample_phase_ui=0)
        record(rank,"CA","command",settings,loads["command"])
        groups[-1]["clock_delay_ps"]=ck
        lanes=topology["lanes"]
        if not 1<=len(lanes)<=16:
            raise ValueError("Specify one to sixteen lanes per rank.")
        seen=set()
        for lane,paths in lanes.items():
            _name(lane)
            if seen.intersection(paths["data"]):
                raise ValueError("DQ signal repeated in more than one lane.")
            seen.update(paths["data"])
            for direction in ("write","read"):
                state=spec[direction]
                terms=loads[direction]
                reverse=direction=="read"
                dqs=_path(paths["strobe"],terms["dqs"],reverse,warnings)
                dq={_name(k):_path(v,terms["dq"],reverse,warnings) for k,v in paths["data"].items()}
                settings=dict(base,**_options(state),rate_mtps=rate,strobe=dqs,data=dq)
                level=None
                if reverse:
                    settings.update(auto_train=state["auto_train"],sample_phase_ui=.5)
                else:
                    target=ck+_num(state["level"],"target_offset_ps",0)
                    dqs_arrival=_edge(dqs,ui,state["rise_ps"],spui,warnings)
                    level=_level(dqs_arrival-target,state["level"])
                    level.update(target_ps=target,clock_delay_ps=ck)
                    dqs["delay_ps"]+=level["adjust_ps"]
                    for path in dq.values():
                        path["delay_ps"]+=level["adjust_ps"]-.5*ui
                    settings["sample_phase_ui"]=0
                    # Apply the physical tap shift, then check its actual
                    # crossing against the CK target on the sampled grid.
                    actual=_edge(dqs,ui,state["rise_ps"],spui,warnings)-target
                    margin=state["level"]["tolerance_ps"]-abs(actual)
                    level.update(residual_ps=float(actual),margin_ps=float(margin),passed=bool(margin>=0))
                record(rank,lane,direction,settings,terms,level)

    failed=sum(not g["passed"] for g in groups)
    result=dict(rate_mtps=rate,clock_MHz=rate/2,command_mtps=rate/(2*cycle_count),
                command_cycles=cycle_count,rank_count=len(ranks),failed_groups=failed,
                within_budget=failed==0,worst_margin_ps=min(g["worst_margin_ps"] for g in groups),
                groups=groups,warnings=sorted(warnings),assumptions=spec)
    if out is not None:
        out=Path(out)
        out.mkdir(exist_ok=True,parents=True)
        with (out/"memory.csv").open("w",newline="",encoding="utf8") as stream:
            writer=csv.writer(stream)
            writer.writerow(["rank","lane","direction","signal","arrival_ps","sample_ps",
                             "setup_or_level_margin_ps","hold_or_level_margin_ps","passed"])
            writer.writerows(rows)
        report.render(out/"report.html","Memory interface timing",result,charts)
    return result
