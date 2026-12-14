"""Steady parallel duct networks with optional recirculation and counterflow cooling."""
from pathlib import Path
import csv
import math
import numpy as np
from scipy.optimize import brentq
from . import report


def _check(data, keys):
    if not isinstance(data,dict) or set(data)-set(keys.split()):
        raise ValueError("Expected only "+keys)


def _num(value, minimum=0, maximum=1e12):
    if type(value) not in (int,float) or not minimum<=value<=maximum:
        raise ValueError(f"Expected a number in [{minimum}, {maximum}]")
    return float(value)


def _name(name):
    if not isinstance(name,str) or not name.strip() or name.lstrip()[0] in "=+-@":
        raise ValueError("Expected a nonempty component name.")
    return name


def _table(rows):
    if not isinstance(rows,list) or not 2<=len(rows)<=200:
        raise ValueError("Use at least two curve points and at most 200.")
    if any(not isinstance(row,list) or len(row)!=2 for row in rows):
        raise ValueError("Expected a two-column table.")
    x,y=np.array([[_num(v) for v in row] for row in rows]).T
    if np.any(np.diff(x)<=0):
        raise ValueError("Curve abscissas must increase.")
    return x,y


def _friction(re,rough):
    if re<=2300:
        return 64/re if re else 0.
    def turbulent(r):
        return (-1.8*math.log10((rough/3.7)**1.11+6.9/r))**-2
    if re<4000:
        return 64/2300+(turbulent(4000)-64/2300)*(re-2300)/1700
    return turbulent(re)


def _segment(segment,rho,mu):
    _check(segment,"name diameter_mm area_mm2 length_mm roughness_mm k screen power_W ua_W_K limit_C")
    name=_name(segment["name"])
    d=_num(segment["diameter_mm"],1e-4,1e6)*1e-3
    area=_num(segment.get("area_mm2",math.pi*d*d*250000),1e-8)*1e-6
    length=_num(segment.get("length_mm",0))*1e-3
    rough=_num(segment.get("roughness_mm",0),0,50*d)*1e-3/d
    k=_num(segment.get("k",0))
    power=_num(segment.get("power_W",0))
    ua=_num(segment.get("ua_W_K",0))
    limit=segment.get("limit_C")
    if limit is not None:
        _num(limit,-273.15)
    if (power or limit is not None) and not ua:
        raise ValueError("Heated or monitored components require ua_W_K.")
    screen=segment.get("screen")
    if screen is not None:
        _check(screen,"open_fraction hole_mm re_k")
        fraction=_num(screen["open_fraction"],1e-5,1)
        hole=_num(screen["hole_mm"],1e-5)*1e-3
        rx,ky=_table(screen["re_k"])
        if min(rx)<=0 or min(ky)<=0 or any(np.diff(rx*rx*ky)<=0):
            raise ValueError("Use positive screen Re and K with increasing Re squared times K.")
        lx,ly=np.log(rx),np.log(ky)
    if not length and not k and screen is None:
        raise ValueError("Each segment must contribute hydraulic resistance.")

    def evaluate(flow,detail=False):
        velocity=flow/area
        re=rho*velocity*d/mu
        friction=_friction(re,rough)
        screen_re=screen_dp=0.
        outside=False
        if screen is not None and flow>0:
            screen_re=rho*velocity/fraction*hole/mu
            outside=not rx[0]<=screen_re<=rx[-1]
            screen_k=math.exp(np.interp(math.log(screen_re),lx,ly))
            screen_dp=screen_k*.5*rho*(velocity/fraction)**2
        dp=(k+friction*length/d)*.5*rho*velocity**2+screen_dp
        if not detail:
            return dp
        return dict(component=name,flow_L_min=flow*60000,velocity_m_s=velocity,Re=re,
                    friction=friction,screen_Re=screen_re,screen_Pa=screen_dp,clamped=bool(outside),
                    drop_Pa=dp,power_W=power,ua_W_K=ua,limit_C=limit)
    return evaluate


def _circuit(data):
    _check(data,"rho_kg_m3 cp_J_kgK mu_Pa_s curve common branches")
    rho=_num(data["rho_kg_m3"],1e-6,1e5)
    mu=_num(data["mu_Pa_s"],1e-10)
    cp=_num(data["cp_J_kgK"],1e-6)
    q,p=_table(data["curve"])
    if q[0]!=0 or p[-1]!=0 or np.any(np.diff(p)>=0):
        raise ValueError("Curve must decrease from shutoff at zero flow to zero pressure.")
    branches=data["branches"]
    common=data.get("common",[])
    if not isinstance(branches,dict) or not 1<=len(branches)<=16 or "common" in branches:
        raise ValueError("Use 1..16 named parallel branches. Reserve common for shared elements.")
    paths={}
    for name,row in {"common":common,**branches}.items():
        if not isinstance(row,list) or len(row)>32 or (name!="common" and not row):
            raise ValueError("Use 1..32 series elements per branch.")
        paths[_name(name)]=[_segment(s,rho,mu) for s in row]
        if len(set(s["name"] for s in row))!=len(row):
            raise ValueError("Duplicate component name within path.")
    shared=paths.pop("common")

    def operating(speed):
        supply_q=q*speed/60000
        supply_p=p*speed**2
        max_q=supply_q[-1]
        def flows(delta):
            result={}
            for name,series in paths.items():
                def error(x):
                    return sum(element(x*max_q) for element in series)-delta
                fraction=1 if error(1)<=0 else brentq(error,0.,1.,xtol=1e-14)
                result[name]=fraction*max_q
            return result
        def residual(delta):
            total=sum(flows(delta).values())
            return np.interp(total,supply_q,supply_p)-sum(elem(total) for elem in shared)-delta
        delta=brentq(residual,0.,supply_p[0],xtol=1e-12)
        split=flows(delta)
        total=sum(split.values())
        head=float(np.interp(total,supply_q,supply_p))
        if any(x<=0 for x in split.values()) or total>=max_q:
            raise ValueError("Operating point unresolved. Check unit scales.")
        paths_out={}
        pressure_error=0.
        for name,series in {"common":shared,**paths}.items():
            pressure=head if name=="common" else delta
            records=[]
            for element in series:
                item=element(split.get(name,total),True)
                pressure-=item["drop_Pa"]
                item["outlet_Pa"]=pressure
                records.append(item)
            pressure_error=max(pressure_error,abs(pressure-(delta if name=="common" else 0)))
            paths_out[name]=records
        if pressure_error>1e-6*max(1,head):
            raise ValueError("Pressure balance failed. Check branch resistance ratios.")
        return dict(flow_L_min=total*60000,head_Pa=head,hydraulic_W=total*head,
                    capacity_W_K=total*rho*cp,pressure_error_Pa=pressure_error,paths=paths_out)
    return operating


def _exchange(ua,c1,c2):
    minimum,maximum=sorted([c1,c2])
    ntu=ua/minimum
    ratio=minimum/maximum
    if ratio==1:
        return ntu/(1+ntu)
    numerator=-math.expm1(-ntu*(1-ratio))
    return numerator/(1-ratio+ratio*numerator)


def _heat(circuit,inlet):
    peaks=[]
    capacity=circuit["capacity_W_K"]
    def series(items,temp,cap):
        for item in items:
            item["inlet_C"]=temp
            if item["ua_W_K"]:
                effective=-cap*math.expm1(-item["ua_W_K"]/cap)
                wall=temp+item["power_W"]/effective
                peaks.append(wall)
                item["wall_C"]=wall
                if item["limit_C"] is not None:
                    item["margin_K"]=item["limit_C"]-wall
            temp+=item["power_W"]/cap
            item["outlet_C"]=temp
        return temp
    start=series(circuit["paths"]["common"],inlet,capacity)
    mixed=start
    for name,items in circuit["paths"].items():
        if name=="common":
            continue
        ratio=items[0]["flow_L_min"]/circuit["flow_L_min"]
        mixed+=ratio*(series(items,start,ratio*capacity)-start)
    circuit.update(inlet_C=inlet,outlet_C=mixed)
    return peaks


def solve(spec,out=None):
    _check(spec,"primary secondary exchanger_ua_W_K inlet_C speeds")
    primary=_circuit(spec["primary"])
    closed="secondary" in spec
    if closed!=("exchanger_ua_W_K" in spec):
        raise ValueError("Secondary circuit and exchanger UA must be supplied together.")
    if closed:
        secondary=_circuit(spec["secondary"])
        ua=_num(spec["exchanger_ua_W_K"],1e-8)
    inlet=_num(spec["inlet_C"],-273.14,1e4)
    speeds=spec["speeds"]
    if not isinstance(speeds,list) or not 1<=len(speeds)<=61:
        raise ValueError("Use 1..61 rising speed fractions.")
    cases=[]
    rows=[]
    limits=0
    warnings={"Steady constant-property flow. No gravity, leakage, fluid storage, pump heat or temperature-dependent UA."}
    for speed in speeds:
        speed=_num(speed,.01,1)
        if cases and speed<=cases[-1]["speed"]:
            raise ValueError("Use increasing speed fractions up to 1.")
        hot=primary(speed)
        groups={"primary":hot}
        case=dict(speed=speed,primary_flow_L_min=hot["flow_L_min"],primary_head_Pa=hot["head_Pa"],
                  hydraulic_W=hot["hydraulic_W"])
        power=sum(row["power_W"] for path in hot["paths"].values() for row in path)
        c1=hot["capacity_W_K"]
        start=inlet
        if closed:
            cold=secondary(speed)
            groups["secondary"]=cold
            if any(row["power_W"] for path in cold["paths"].values() for row in path):
                raise ValueError("Put all heat sources on the primary loop.")
            c2=cold["capacity_W_K"]
            eff=_exchange(ua,c1,c2)
            start=inlet+power/(eff*min(c1,c2))-power/c1
            _heat(cold,inlet)
            case.update(effectiveness=eff,secondary_flow_L_min=cold["flow_L_min"],
                        secondary_head_Pa=cold["head_Pa"],secondary_exit_C=inlet+power/c2)
            case["hydraulic_W"]+=cold["hydraulic_W"]
        peaks=_heat(hot,start)
        if not peaks:
            raise ValueError("Use at least one primary wall with ua_W_K.")
        error=abs((hot["outlet_C"]-start)*c1-power)
        if closed:
            error=max(error,abs(eff*min(c1,c2)*(hot["outlet_C"]-inlet)-power))
        if error>max(power,1)*1e-7:
            raise ValueError("Thermal balance failed.")
        case.update(peak_wall_C=max(peaks),primary_inlet_C=start,primary_exit_C=hot["outlet_C"],
                    balance_error_W=error,heat_W=power,pressure_error_Pa=max(g["pressure_error_Pa"] for g in groups.values()))
        cases.append(case)
        for label,circuit in groups.items():
            for name,path in circuit["paths"].items():
                for row in path:
                    rows.append(dict(speed=speed,circuit=label,path=name,**row))
                    limits+=int(row.get("margin_K",0)<0)
                    if row["clamped"]:
                        warnings.add("Screen K clamped at a table endpoint. Extend the measured range.")
                    if 2300<row["Re"]<4000:
                        warnings.add("At least one duct uses interpolated transition friction.")
                    if row["Re"]>1e8:
                        warnings.add("Reynolds number exceeds the supported turbulent correlation range.")
    result=dict(primary_flow_L_min=cases[-1]["primary_flow_L_min"],
                peak_wall_C=max(c["peak_wall_C"] for c in cases),
                max_balance_error_W=max(c["balance_error_W"] for c in cases),
                exceeded_limits=limits,cases=cases,paths=rows,warnings=sorted(warnings))
    if out is not None:
        out=Path(out)
        out.mkdir(parents=True,exist_ok=True)
        for file,records in [("sweep.csv",cases),("paths.csv",rows)]:
            with (out/file).open("w",encoding="utf8",newline="") as stream:
                writer=csv.DictWriter(stream,fieldnames=list(dict.fromkeys(k for r in records for k in r)))
                writer.writeheader()
                writer.writerows(records)
        charts=[]
        if len(speeds)>1:
            for name,unit,fields in [
                ("Wall and bulk temperature","deg C",["peak_wall_C","primary_inlet_C","primary_exit_C","secondary_exit_C"]),
                ("Primary flow","L/min",["primary_flow_L_min"]),
                ("Primary pressure","Pa",["primary_head_Pa"]),
                ("Secondary flow","L/min",["secondary_flow_L_min"]),
                ("Secondary pressure","Pa",["secondary_head_Pa"]),
                ("Hydraulic power","W",["hydraulic_W"])]:
                lines={key:[case[key] for case in cases] for key in fields if key in cases[0]}
                if lines:
                    charts.append(dict(name=name,x=speeds,xunit="speed ratio",yunit=unit,lines=lines))
        report.render(out/"report.html","Cooling circuit operating points",result,charts)
    return result
