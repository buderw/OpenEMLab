"""Compare rank timing before and after routing with an SSO-derived uncertainty budget."""
import math
from . import memory, poweraware, report


def solve(spec, out=None):
    post = spec["memory"]
    sso = spec["switching"]
    if post["rate_mtps"] != sso["rate_mtps"]:
        raise ValueError("Match switching and memory data rates")
    noise = poweraware.solve(sso)
    sensitivity = float(spec["relative_delay_ps_per_V"])
    if not math.isfinite(sensitivity) or sensitivity < 0:
        raise ValueError("Expected nonnegative differential delay sensitivity")
    guard = sensitivity*(max(0,noise["peak_tx_droop_mV"])+noise["peak_ground_shift_mV"])*.001
    stressed = post.copy()
    for key in ("command","read","write"):
        state = post[key]
        stressed[key] = dict(state, uncertainty_ps=state.get("uncertainty_ps",0)+guard)
    cases = {"planned":dict(post,ranks=spec["planned_ranks"]), "routed":post, "stressed":stressed}
    rows = {}
    details = {}
    warnings = set(noise["warnings"])
    for case, study in cases.items():
        solved = memory.solve(study)
        warnings.update(solved["warnings"])
        details[case] = solved["groups"]
        keys = set()
        for group in solved["groups"]:
            for signal, data in group["timing"]["data"].items():
                k = (group["rank"],group["lane"],group["direction"],signal)
                keys.add(k)
                row = rows.setdefault(k,dict(rank=k[0],lane=k[1],direction=k[2],signal=signal))
                row[case] = {field:data[field] for field in ("setup_margin_ps","hold_margin_ps","delay_ps")}
                row[case]["margin_ps"] = min(data["setup_margin_ps"],data["hold_margin_ps"])
        if case == "planned":
            expected = keys
        elif keys != expected:
            raise ValueError("Planned and routed ranks, lanes and signals must match")
    for row in rows.values():
        row["routing_delta_ps"] = row["routed"]["margin_ps"]-row["planned"]["margin_ps"]
    worst = min(r["stressed"]["margin_ps"] for r in rows.values())
    warnings.add("Shared peak droop and ground shift budget applies to setup and hold. Leveling uses nominal crossings.")
    result = dict(headline=f"{worst:.2f} ps worst stressed signal margin", guard_ps=guard,
                  peak_droop_mV=noise["peak_tx_droop_mV"],ground_shift_mV=noise["peak_ground_shift_mV"],
                  switching_failures=noise["switching_failures"], signals=list(rows.values()),groups=details,
                  within_budget=bool(solved["within_budget"] and not noise["switching_failures"]),
                  warnings=sorted(warnings))
    if out:
        report.render(out/"report.html","Memory routing and supply budget",result,[
            dict(name=key,x=list(range(len(rows))),xunit="signal index",yunit="ps",
                 lines={case:[r[case][key] for r in rows.values()] for case in cases})
            for key in ("setup_margin_ps","hold_margin_ps","margin_ps")])
    return result
