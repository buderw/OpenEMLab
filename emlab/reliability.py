"""Periodic thermal missions, calibrated relative life and a free laminated strip."""
import csv
import math
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
from . import heatnet, report

KB_EV_K = 8.617333262145e-5


def _check(obj, allowed):
    if not isinstance(obj,dict) or set(obj)-set(allowed.split()):
        raise ValueError(f"Use only the following fields: {allowed}")


def _n(obj,key,low=-1e15,high=1e15,default=None):
    v=obj.get(key,default)
    if type(v) not in (float,int) or not low<=v<=high:
        raise ValueError(f"Expected {key} in [{low}, {high}].")
    return float(v)


def _temp(obj,key):
    return _n(obj,key,-273.149,10000)


def _mission(spec):
    """Return held load states or the solved endpoints of a transient package study."""
    if ("states" in spec)==("heatnet" in spec):
        raise ValueError("Supply exactly one of states or heatnet.")
    if "states" in spec:
        states=spec["states"]
        if "mode_loads" in spec or not isinstance(states,list) or not 1<=len(states)<=5000:
            raise ValueError("Use 1 to 5000 states without mode_loads.")
        return states
    package=spec["heatnet"]
    if "dt_s" not in package:
        raise ValueError("Use a transient heatnet profile.")
    loads=spec.get("mode_loads",{})
    if not isinstance(loads,dict) or set(loads)-{m["name"] for m in package["modes"]}:
        raise ValueError("Use known heatnet modes for mode_loads.")
    states=[]
    with TemporaryDirectory() as root:
        heatnet.solve(package,root)
        prev=0.
        with (Path(root)/"thermal.csv").open(encoding="utf8") as stream:
            for row in csv.DictReader(stream):
                time=float(row["time_s"])
                values={name:float(row["temperature_C_"+name]) for name in package["nodes"]}
                item=loads.get(row["mode"],{})
                _check(item,"density_A_mm2 force_N moment_N_mm")
                states.append(dict(duration_s=time-prev,temperature_C=values,**item))
                prev=time
    return states


def _cycles(values):
    """Closed-block rainflow. Rotate to a global maximum to avoid residual half cycles."""
    x=np.asarray(values,float)
    x=x[x!=np.roll(x,1)]
    if not len(x):
        return []
    x=np.roll(x,-x.argmax())
    turns=x[(x-np.roll(x,1))*(x-np.roll(x,-1))>0]
    stack=[]
    cycles=[]
    for y in [*turns,turns[0]]:
        stack.append(float(y))
        while len(stack)>=3 and abs(stack[-1]-stack[-2])>=abs(stack[-2]-stack[-3]):
            cycles.append(abs(stack[-2]-stack[-3]))
            del stack[-3:-1]
    return cycles


def _beam(cfg,states,reference):
    """Unit-width laminate resultants about the geometric midplane, in mm, N and MPa."""
    _check(cfg,"length_mm width_mm layers")
    length=_n(cfg,"length_mm",1e-9)
    width=_n(cfg,"width_mm",1e-9)
    layers=cfg["layers"]
    if not isinstance(layers,list) or not 1<=len(layers)<=32:
        raise ValueError("Use 1 to 32 bonded layers.")
    thick=[_n(item,"thickness_mm",1e-9) for item in layers]
    z=-sum(thick)/2
    matrix=np.zeros((2,2))
    load=np.array([[_n(s,key,default=0) for s in states] for key in ("force_N","moment_N_mm")])/width
    faces=[]
    for item,h in zip(layers,thick):
        _check(item,"node thickness_mm modulus_MPa cte_ppm_K")
        E=_n(item,"modulus_MPa",1e-9)
        mid=z+h/2
        matrix+=E*h*np.array([[1,mid],[mid,mid**2+h*h/12]])
        delta=np.array([_temp(s["temperature_C"],item["node"])-reference for s in states])
        strain=1e-6*_n(item,"cte_ppm_K")*delta
        load+=E*h*np.outer([1,mid],strain)
        faces.extend([(z,E,strain),(z+h,E,strain)])
        z+=h
    extension,kappa=np.linalg.solve(matrix,load)
    stress=np.array([E*(extension+kappa*z-e) for z,E,e in faces])
    return kappa*length**2/8,kappa,stress


def solve(spec,out=None):
    _check(spec,"states heatnet mode_loads repeats reference_C beam joint electromigration")
    if not {"beam","joint","electromigration"}.intersection(spec):
        raise ValueError("Choose beam, joint or electromigration.")
    repeats=spec["repeats"]
    if type(repeats)!=int or not 1<=repeats<=10**12:
        raise ValueError("Use an integer repeat count from 1 to 1e12.")
    states=_mission(spec)
    for s in states:
        _check(s,"duration_s temperature_C density_A_mm2 force_N moment_N_mm")
        if not isinstance(s["temperature_C"],dict) or not s["temperature_C"]:
            raise ValueError("Provide temperatures by node.")
        for name in s["temperature_C"]:
            _temp(s["temperature_C"],name)
        if "density_A_mm2" in s:
            _n(s,"density_A_mm2",0)
        if "beam" not in spec and ("force_N" in s or "moment_N_mm" in s):
            raise ValueError("Mechanical resultants require beam.")
    duration=np.array([_n(s,"duration_s",1e-12) for s in states])
    end=duration.cumsum()
    reference=_temp(spec,"reference_C") if "joint" in spec or "beam" in spec else None
    warnings=["Periodic, prescribed states. Check calibration range and convergence independently before making service-life decisions."]
    if "heatnet" in spec:
        warnings.append("Repeats use the same transient block including the last-to-first return. Check thermal recovery before repeating.")
    result=dict(mission_hours=float(end[-1]*repeats/3600),repeats=repeats,warnings=warnings,assumptions=spec)
    columns=dict(end_s=end,duration_s=duration)
    charts=[]
    damages=[]

    def chart(name,unit,series):
        if len(states)>1:
            charts.append(dict(name=name,x=end,xunit="s",yunit=unit,lines=series))

    if "beam" in spec:
        bow,kappa,stress=_beam(spec["beam"],states,reference)
        for i,sigma in enumerate(stress):
            columns[f"layer_{i//2+1}_{'top' if i%2 else 'bottom'}_MPa"]=sigma
        peak=np.unravel_index(np.abs(stress).argmax(),stress.shape)
        columns.update(midspan_bow_mm=bow,curvature_per_mm=kappa)
        result.update(peak_abs_stress_MPa=float(abs(stress[peak])),peak_abs_bow_mm=float(abs(bow).max()),
                      stress_layer_from_bottom=int(peak[0]//2+1),stress_state=int(peak[1]+1))
        chart("Elastic outer-fiber stresses","MPa",{"minimum":stress.min(axis=0),"maximum":stress.max(axis=0)})
        chart("Midspan bow","mm",{"signed bow":bow})
        warnings.append("Free bonded strip with small deflection and uniform temperature per layer. Lateral and dynamic effects are omitted.")
        if np.max(abs(kappa))*spec["beam"]["length_mm"]>.1:
            warnings.append("Large strip rotation may invalidate small-deflection bow.")

    if "joint" in spec:
        j=spec["joint"]
        _check(j,"package board x_mm y_mm height_mm reference_range reference_cycles exponent")
        mismatch=np.zeros(len(states))
        for key,sign in [("package",1),("board",-1)]:
            side=j[key]
            _check(side,"node cte_ppm_K")
            temperatures=np.array([_temp(s["temperature_C"],side["node"]) for s in states])
            mismatch+=sign*_n(side,"cte_ppm_K")*1e-6*(temperatures-reference)
            columns[key+"_C"]=temperatures
        x,y=_n(j,"x_mm"),_n(j,"y_mm")
        h=_n(j,"height_mm",1e-9)
        shear=mismatch*math.hypot(x,y)/h
        ranges=_cycles(shear)
        ref=_n(j,"reference_range",1e-15)
        cycles=_n(j,"reference_cycles",1)
        power=_n(j,"exponent",1e-9,20)
        logs=[power*(math.log(span)-math.log(ref))-math.log(cycles) for span in ranges]
        if any(abs(v)>550 for v in logs):
            raise ValueError("Fatigue ratio out of range. Check calibration and geometry.")
        damage=sum(math.exp(v) for v in logs)
        damages.append(damage*repeats)
        result["joint"]=dict(cycles_per_block=len(ranges),ranges=ranges,damage_per_block=damage,
                             mission_damage=damage*repeats,blocks_to_unit_damage=1/damage if damage else None)
        columns.update(shear_x=mismatch*x/h,shear_y=mismatch*y/h,signed_radial_shear=shear)
        chart("Joint shear strain","strain",{"x":columns["shear_x"],"y":columns["shear_y"],"radial":shear})
        warnings.append("Joint fatigue uses free differential expansion and a calibrated total shear-range curve. No local creep or plasticity solution.")

    if "electromigration" in spec:
        em=spec["electromigration"]
        _check(em,"node reference_A_mm2 reference_C reference_hours exponent activation_eV")
        j0=_n(em,"reference_A_mm2",1e-15)
        t0=_temp(em,"reference_C")+273.15
        hours=_n(em,"reference_hours",1e-15)
        n=_n(em,"exponent",1e-9,20)
        energy=_n(em,"activation_eV",0,20)
        current=np.array([_n(s,"density_A_mm2",0) for s in states])
        t=np.array([_temp(s["temperature_C"],em["node"]) for s in states])
        rate=np.zeros_like(t)
        on=current>0
        lograte=n*np.log(current[on]/j0)+energy/KB_EV_K*(1/t0-1/(t[on]+273.15))-math.log(hours)
        if np.any(abs(lograte)>550):
            raise ValueError("Black lifetime ratio out of range. Check calibration and temperatures.")
        rate[on]=np.exp(lograte)
        damage=float(rate@duration/3600)
        damages.append(damage*repeats)
        result["electromigration"]=dict(damage_per_block=damage,mission_damage=damage*repeats,
                                      equivalent_hours=float(end[-1]/3600/damage) if damage else None)
        columns.update(conductor_C=t,density_A_mm2=current,damage_per_hour=rate)
        chart("Electromigration damage rate","1/h",{"Black model":rate})
        warnings.append("Uses supplied current density magnitude. Reversal, incubation and current crowding within an element are omitted.")
    if damages:
        result["max_damage"]=max(damages)
    if not all(np.isfinite(v).all() for v in columns.values()) or not np.isfinite(damages).all():
        raise ValueError("Nonfinite reliability estimate. Check units and calibration.")
    if out is not None:
        out=Path(out)
        out.mkdir(exist_ok=True,parents=True)
        with (out/"sweep.csv").open("w",newline="",encoding="utf8") as stream:
            writer=csv.writer(stream)
            writer.writerow(columns)
            writer.writerows(zip(*columns.values()))
        report.render(out/"report.html","Thermal mission and calibrated fatigue",result,charts)
    return result
