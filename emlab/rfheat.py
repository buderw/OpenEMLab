"""Steady multi-tone RF dissipation and lumped thermal feedback on a uniform coupon."""
from pathlib import Path
import csv
import numpy as np
from . import heatnet,pair3d,report,network
from .materials import _number


def solve(spec,out=None):
    coupon=spec["coupon"]
    thermal=spec["thermal"]
    if "dt_s" in thermal or "modes" in thermal or any(
            "throttle" in node or "switched_F" in node for node in thermal["nodes"].values()):
        raise ValueError("Use passive steady thermal nodes and no preassigned modes.")
    copper=spec["copper_node"]
    dielectric=spec["dielectric_node"]
    if not {copper,dielectric}<=thermal["nodes"].keys() or copper==dielectric:
        raise ValueError("Choose two distinct thermal nodes.")
    tones=np.array(spec["incident_W"],float)
    if tones.ndim!=1 or not np.all(np.isfinite(tones)) or min(tones,default=-1)<0 or tones.sum()<=0:
        raise ValueError("Supply nonnegative incident powers with positive total.")
    reference=_number(spec,"reference_C",20,minimum=-273,maximum=1000)
    alpha=_number(spec,"alpha_per_K",.00393,maximum=.05)
    rho=_number(coupon,"rho_ohm_m",minimum=1e-12)
    temp=float(thermal["ambient_C"])
    history=[]
    for iteration in range(1,21):
        rho_t=rho*(1+alpha*(temp-reference))
        if rho_t<=0:
            raise ValueError("Invalid temperature-dependent resistivity.")
        result=pair3d.solve(dict(coupon,rho_ohm_m=rho_t))
        if result["max_energy_error"]>1e-6:
            raise ValueError("RF wave and heat balance failed.")
        if len(tones)!=len(result["frequency_hz"]):
            raise ValueError("One incident power per frequency required.")
        heat={key:float(tones@[row[key] for row in result["power_fractions"]]) for key in result["power_fractions"][0]}
        cu=sum(v for k,v in heat.items() if k.startswith(("trace_","plane_")))
        powers={copper:cu,dielectric:sum(heat.values())-cu}
        solution=heatnet.solve(dict(thermal,modes=[dict(name="RF",power_W=powers)]))
        next_temp=solution["modes"]["RF"]["final_C"][copper]
        history.append(dict(step=iteration,rho_ohm_m=rho_t,copper_C=next_temp,
                            copper_W=cu,dielectric_W=powers[dielectric],residual_K=abs(next_temp-temp)))
        if abs(next_temp-temp)<.001:
            break
        temp=next_temp
    else:
        raise ValueError("RF electrothermal feedback failed to converge within 20 iterations.")
    warnings=result["warnings"]+solution["warnings"]+[
        "Powers are time averages of distinct near differential tones. All metal shares one thermal node and all dielectric loss a second. Only resistivity changes with temperature."]
    s=np.array(result["s_real"])+1j*np.array(result["s_imag"])
    f=np.array(result["frequency_hz"])
    summary=dict(iterations=iteration,peak_C=solution["peak_C"],copper_C=next_temp,
                 incident_W=float(tones.sum()),absorbed_W=sum(heat.values()),absorbed_by_region_W=heat,
                 max_energy_error=result["max_energy_error"],thermal=solution,history=history,
                 frequency_hz=f.tolist(),warnings=warnings)
    if out is not None:
        out=Path(out)
        network.write(out/"channel.s4p",f,s,result["z0_ohm"])
        with (out/"thermal.csv").open("w",newline="") as stream:
            w=csv.DictWriter(stream,fieldnames=list(history[0]))
            w.writeheader()
            w.writerows(history)
        metal=np.array([sum(v for k,v in row.items() if k.startswith(("trace_","plane_"))) for row in result["power_fractions"]])
        other=np.array([sum(row.values()) for row in result["power_fractions"]])-metal
        charts=[dict(name="Absorbed power by tone",x=f/1e9,xunit="GHz",yunit="mW",
                     lines={"copper":metal*tones*1000,"dielectric":other*tones*1000})]
        if len(history)>1:
            charts.append(dict(name="Feedback convergence",x=list(range(1,iteration+1)),xunit="step",yunit="deg C",
                               lines={"copper":[v["copper_C"] for v in history]}))
        report.render(out/"report.html","RF loss and temperature",summary,charts)
    return summary
