"""Escalate routed layout findings to selected electrical channel simulations."""
from hashlib import sha256
from pathlib import Path
import csv
import json
import numpy as np

from . import autopair,experiment,network,pair,report,routes,rules


def extraction(channel,board):
    from .serial import signaling
    from .dc import _positive
    study=dict(channel["settings"],board=str(board),nets=channel["nets"])
    if "protocol" not in channel:
        return study,_positive(channel["rate_mtps"],"rate_mtps")
    if "rate_mtps" in channel or {"frequency_hz","start_hz","stop_hz","points"}&set(study):
        raise ValueError("Use either protocol extraction or explicit sweep settings")
    cfg=channel["protocol"]
    _,_,_,baud=signaling(cfg["profile"])
    ny=baud/2
    per=cfg["samples_per_nyquist"]
    harmonics=cfg["nyquist_multiple"]
    if type(per)!=int or type(harmonics)!=int or min(per,harmonics)<1 or not 2<=per*harmonics<=1001:
        raise ValueError("Select 2..1001 positive sweep frequencies")
    study["frequency_hz"]=(ny*np.arange(1,per*harmonics+1)/per).tolist()
    if channel["method"]=="autopair":
        er=_positive(cfg["max_er"],"max_er")
        resolution=_positive(cfg["cells_per_wavelength"],"cells per wavelength")
        cap=299792458000/(ny*harmonics*np.sqrt(er)*resolution)
        window=study["window"]
        study["window"]=dict(window,mesh_mm=float(min(cap,_positive(window["mesh_mm"],"mesh"))))
    return study,baud/1e6


def solve(spec,out=None):
    board=Path(spec["board"])
    geometry=rules.solve(dict(board=str(board),groups=spec.get("groups",{}),rules=spec["rules"]))
    warnings=list(geometry.get("warnings",[]))
    channels={}
    charts=[]
    details=[]
    def verify_source():
        if sha256(board.read_bytes()).hexdigest()!=geometry["board_sha256"]:
            raise ValueError("Layout changed during verification")
    for channel in spec["channels"]:
        name=channel["name"]
        nets=channel["nets"]
        if (not name or name in channels or len(nets)!=2 or len(set(nets))!=2 or
                not set(nets)<=set(geometry["groups"])):
            raise ValueError("Use unique channels with two distinct routed nets")
        triggers=channel["on_rules"]
        if not isinstance(triggers,list) or not set(triggers)<=set(geometry["checks"]):
            raise ValueError("Unknown escalation rule")
        if channel["method"] not in ("route","autopair") or "board" in channel["settings"] or "nets" in channel["settings"]:
            raise ValueError("Select route or autopair and inherit the board and nets")
        if not channel["limits"]:
            raise ValueError("Provide electrical limits")
        matches=[i for i,v in enumerate(geometry["violations"])
                 if v["rule"] in triggers and {v["net"],v["other"]}.intersection(nets)]
        trace=dict(finding_indices=matches,nets=nets,method=channel["method"])
        channels[name]=trace
        if triggers and not matches:
            trace.update(status="skipped",reason="No triggering findings on this pair")
            continue
        verify_source()
        study,rate=extraction(channel,board)
        trace["rate_mtps"]=rate
        if "protocol" in channel:
            trace["sweep_Hz"]=study["frequency_hz"]
            if "window" in study:
                trace["mesh_mm"]=study["window"]["mesh_mm"]
        if channel["method"]=="route":
            model=pair.solve(routes.extract(study))
        else:
            model=autopair.solve(study)
            trace["route_plan"]=model["route_plan"]
        verify_source()
        f=np.array(model["frequency_hz"])
        s=np.array(model["s_real"])+1j*np.array(model["s_imag"])
        metrics,curves,_=network.analyze(f,s,model["z0_ohm"],rate)
        warnings.extend(model.get("warnings",[]))
        warnings.extend(metrics.get("warnings",[]))
        checks={}
        for key,bounds in channel["limits"].items():
            if not bounds or set(bounds)-{"min","max"}:
                raise ValueError("Use min and/or max in electrical checks")
            value=experiment.access(metrics,key)
            margins={}
            for side,bound in bounds.items():
                delta=value-experiment.quantity(bound,key)
                margins[side]=delta if side=="min" else -delta
            if "min" in margins and "max" in margins and margins["min"]+margins["max"]<0:
                raise ValueError("Conflicting check limits")
            passed=min(margins.values())>=0
            checks[key]=dict(value=value,margins=margins,passed=passed)
            details.append([json.dumps(name),json.dumps(key),value,min(margins.values()),passed])
        trace.update(status="passed" if all(c["passed"] for c in checks.values()) else "failed",checks=checks)
        for metric in ("insertion_loss_dB","return_loss_near_dB","return_loss_far_dB","Scd21_dB"):
            charts.append(dict(name=f"{name} / {metric}",x=f/1e9,xunit="GHz",yunit="dB",lines={metric:curves[metric]}))
    if not channels:
        raise ValueError("Select at least one channel")
    verify_source()
    skipped=sum(row["status"]=="skipped" for row in channels.values())
    failed=sum(row["status"]=="failed" for row in channels.values())
    warnings.append("Electrical success leaves physical violations open. Skipped channels have no electrical verdict.")
    result=dict(headline=f"{len(channels)-skipped} channels simulated, {failed} outside limits",
                layout_violations=geometry["violation_count"],skipped=skipped,failed_channels=failed,
                layout=geometry,channels=channels,warnings=sorted(set(warnings)))
    if out:
        with (out/"checks.csv").open("w",newline="",encoding="utf8") as stream:
            writer=csv.writer(stream)
            writer.writerow(["channel","metric","value","worst_margin","passed"])
            writer.writerows(details)
        report.render(out/"report.html","Layout to channel verification",result,charts)
    return result
