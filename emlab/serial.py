"""Reusable line-rate profiles and channel screens for selected Touchstone lanes."""
import numpy as np
from . import network, report
from .dc import _positive

# Raw line rates per lane, including coding overhead. Limits remain project inputs.
PROFILES = {
    "pcie3": (8,"NRZ","128b/130b"), "pcie4": (16,"NRZ","128b/130b"),
    "pcie5": (32,"NRZ","128b/130b"), "pcie6": (64,"PAM4","FLIT"),
    "ethernet_100g_lane": (106.25,"PAM4","Ethernet FEC")
}


def signaling(profile):
    if set(profile)-{"preset","line_Gbps","modulation","encoding"}:
        raise ValueError("Unknown profile parameter")
    preset = profile.get("preset","custom")
    if preset!="custom" and preset not in PROFILES:
        raise ValueError("Unknown serial preset")
    rate,mod,encoding = PROFILES.get(preset,(None,None,None))
    rate = _positive(profile.get("line_Gbps",rate),"raw line rate")
    mod = profile.get("modulation",mod)
    encoding = profile.get("encoding",encoding)
    if mod not in ("NRZ","PAM4") or not isinstance(encoding,str) or not encoding:
        raise ValueError("Specify NRZ or PAM4 and an encoding label")
    baud = rate*1e9/(2 if mod=="PAM4" else 1)
    return rate,mod,encoding,baud


def solve(spec,out=None):
    rate,mod,encoding,baud=signaling(spec["profile"])
    ny = baud/2
    band = np.asarray(spec["band_nyquist"],float)
    if band.shape!=(2,) or not np.isfinite(band).all() or not 0<=band[0]<1<=band[1]:
        raise ValueError("Band must include Nyquist and start below it")
    limits = spec["limits"]
    keys = ("insertion_dB","return_dB","conversion_dB","delay_ripple_ps")
    if set(limits)!=set(keys) or not np.isfinite(list(limits.values())).all():
        raise ValueError("Provide insertion, return, conversion and delay ripple limits")
    lanes,charts,warnings = {},[],set()
    for lane in spec["lanes"]:
        name = lane["name"]
        if not name or name in lanes:
            raise ValueError("Duplicate or empty lane")
        f,s,z,info = network.read_info(lane["file"],lane.get("order"),spec.get("z0_ohm",50))
        lo,hi = band*ny
        if f[0]>lo or f[-1]<hi:
            raise ValueError("Touchstone sweep does not cover the requested band")
        grid = np.unique(np.r_[lo,f[(f>lo)&(f<hi)],ny,hi])
        if len(grid)<3:
            raise ValueError("More samples required in measurement band")
        directions = {}
        traces = {}
        for direction,order in [("forward",[0,1,2,3]),("reverse",[2,3,0,1])]:
            summary,raw,_ = network.analyze(f,s[:,order][:,:,order],z,baud/1e6)
            warnings.update(summary["warnings"])
            def sample(k):
                return np.interp(grid,f,raw[k])
            delay = sample("group_delay_ps")
            curves = dict(insertion_dB=sample("insertion_loss_dB"),return_dB=sample("return_loss_near_dB"),
                          conversion_dB=sample("Scd21_dB"),delay_ripple_ps=delay-delay.min())
            traces[direction] = curves
            checks = {}
            for k,v in curves.items():
                margin = v-limits[k] if k=="return_dB" else limits[k]-v
                i = int(margin.argmin())
                checks[k] = dict(value=float(v[i]),margin=float(margin[i]),frequency_Hz=float(grid[i]),
                                 passed=bool(margin[i]>=0))
            directions[direction] = dict(checks=checks,nyquist=summary["nyquist"])
        lanes[name] = dict(directions=directions,ports=info,passed=all(c["passed"] for row in directions.values()
                                                                       for c in row["checks"].values()))
        if "receiver" in spec:
            from . import statistical
            rx=spec["receiver"]
            if set(rx)&{"path","modulation","line_Gbps"}:
                raise ValueError("Receiver inherits lane file, modulation and rate")
            path=dict(file=lane["file"],mode="differential",z0_ohm=z)
            if "order" in lane:
                path["order"]=lane["order"]
            model=statistical.solve(dict(rx,path=path,line_Gbps=rate,modulation=mod))
            lanes[name]["receiver"]=model
            warnings.update(model["warnings"])
            charts.append(dict(name=f"{name} / receiver estimate",x=model["phases_ps"],xunit="ps",
                               yunit="log10 BER",lines=model["log10_ber"]))
        for k in keys:
            charts.append(dict(name=f"{name} / {k}",x=(grid/1e9).tolist(),xunit="GHz",yunit=k.split("_")[-1],
                               lines=dict(limit=[limits[k]]*len(grid),**{d:c[k].tolist() for d,c in traces.items()})))
    if not lanes:
        raise ValueError("Provide at least one channel")
    failed = sum(not lane["passed"] for lane in lanes.values())
    result = dict(headline=f"{failed} of {len(lanes)} lanes outside limits",failed=failed,lanes=lanes,
                  line_Gbps=rate,modulation=mod,encoding=encoding,symbol_GBd=baud/1e9,UI_ps=1e12/baud,
                  nyquist_Hz=ny,limits=limits,warnings=sorted(warnings)+[
                  "Project limits on sampled channel data. Encoding is metadata. Channel limits apply before equalization. No compliance verdict."])
    if out:
        report.render(out/"report.html","Serial channel screens",result,charts)
    return result
