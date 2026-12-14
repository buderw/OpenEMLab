"""Compact package thermal networks. Conductances in W/K, node temperatures in C."""
from pathlib import Path
import csv
import math
import numpy as np
from scipy.sparse.csgraph import connected_components
from . import report

SIGMA = 5.670374419e-8
K = 273.15


def _fields(item, allowed):
    if not isinstance(item, dict) or set(item)-set(allowed.split()):
        raise ValueError(f"Expected object using only {allowed}.")


def _value(item, key, default=None, low=0, high=1e15):
    v = item.get(key, default)
    if type(v) not in (float, int) or not low <= v <= high:
        raise ValueError(f"{key} needs a finite number in [{low}, {high}].")
    return float(v)


def _temp(item, key, default=None):
    return _value(item, key, default, -273.149, 10000)


def _positive(item, key):
    return _value(item, key, low=1e-15)


def _label(name):
    if not isinstance(name, str) or not name.strip() or name.lstrip().startswith(("=", "+", "-", "@")):
        raise ValueError("Expected a nonempty safe node or mode name.")
    return name


def _equilibrium(matrix, rhs, emissive, starts, commands, demand):
    """Implicit thermal feedback and radiation with a damped active-set Newton step."""
    def residual(t):
        fractions = np.ones(len(t))
        jac = matrix + np.diag(4*emissive*(t+K)**3)
        for source, sensor, limit, gain, floor in commands:
            ratio = 1 - gain*(t[sensor]-limit)
            fractions[source] = min(1., max(floor, ratio))
            if floor < ratio < 1:
                jac[source,sensor] += gain*demand[source]
        power = demand*fractions
        return matrix@t + emissive*(t+K)**4 - rhs - power, jac, power, fractions

    t = starts.copy()
    for iteration in range(1,41):
        r, jac, power, fractions = residual(t)
        error = np.max(np.abs(r))
        if error < 1e-9*max(1., demand.sum()):
            return t, power, fractions, iteration
        try:
            delta = np.linalg.solve(jac, r)
        except np.linalg.LinAlgError as exc:
            raise ValueError("Singular thermal system.") from exc
        for backtrack in range(20):
            trial = t-delta*2.**(-backtrack)
            if np.all((trial > -K) & (trial < 10000)) and np.max(abs(residual(trial)[0])) < error:
                t = trial
                break
        else:
            break
    raise ValueError("Thermal iteration failed. Check cooling, powers, feedback gain and step size.")


def solve(spec, out=None):
    """Compute independent equilibria, or integrate a continuous sequence of modes."""
    _fields(spec, "nodes links ambient_C dt_s modes cold_plates coolers")
    nodes, modes = spec["nodes"], spec["modes"]
    if not isinstance(nodes,dict) or not 1 <= len(nodes) <= 64:
        raise ValueError("Use 1 to 64 named nodes.")
    if not isinstance(modes,list) or not 1 <= len(modes) <= 128:
        raise ValueError("Use 1 to 128 modes.")
    names = [_label(k) for k in nodes]
    n = len(names)
    ambient = _temp(spec,"ambient_C")
    transient = "dt_s" in spec
    step = _positive(spec,"dt_s") if transient else None
    temp = np.zeros(n)
    cap = np.zeros(n)
    g = np.zeros((n,n))
    film, rad, solar, switched = np.zeros((4,n))
    limits, commands, plates, tecs = {}, [], [], []
    for i,node in enumerate(nodes.values()):
        _fields(node, "initial_C capacity_J_K ambient_K_W area_m2 h_W_m2K emissivity solar_area_m2 absorptance limit_C switched_F throttle")
        if not transient and "initial_C" in node:
            raise ValueError("initial_C requires dt_s.")
        temp[i] = _temp(node,"initial_C",ambient)
        cap[i] = _positive(node,"capacity_J_K") if transient else _value(node,"capacity_J_K",0)
        switched[i] = _value(node,"switched_F",0)
        if "limit_C" in node:
            limits[i] = _temp(node,"limit_C")
        if "ambient_K_W" in node:
            film[i] += 1/_positive(node,"ambient_K_W")
        if any(k in node for k in ("area_m2","h_W_m2K","emissivity")):
            area = _positive(node,"area_m2")
            film[i] += area*_value(node,"h_W_m2K",0)
            rad[i] = SIGMA*area*_value(node,"emissivity",0,high=1)
        if "solar_area_m2" in node or "absorptance" in node:
            solar[i] = _positive(node,"solar_area_m2")*_value(node,"absorptance",high=1)
        if "throttle" in node:
            c = node["throttle"]
            _fields(c,"sensor setpoint_C gain_per_K minimum_fraction")
            commands.append((i,names.index(c["sensor"]),_temp(c,"setpoint_C"),
                             _positive(c,"gain_per_K"),_value(c,"minimum_fraction",0,high=1)))

    def link(a,b,conductance):
        if a==b:
            raise ValueError("Connect distinct nodes.")
        g[a,a] += conductance
        g[b,b] += conductance
        g[a,b] -= conductance
        g[b,a] -= conductance

    for edge in spec.get("links",[]):
        _fields(edge,"a b resistance_K_W")
        link(names.index(edge["a"]),names.index(edge["b"]),1/_positive(edge,"resistance_K_W"))
    for plate in spec.get("cold_plates",[]):
        _fields(plate,"node ua_W_K flow_kg_s cp_J_kgK inlet_C")
        plates.append((names.index(plate["node"]),_positive(plate,"ua_W_K"),
                       _positive(plate,"flow_kg_s")*_positive(plate,"cp_J_kgK"),_temp(plate,"inlet_C")))
    for cooler in spec.get("coolers",[]):
        _fields(cooler,"cold hot seebeck_V_K current_A resistance_ohm conductance_W_K")
        a,b = names.index(cooler["cold"]),names.index(cooler["hot"])
        link(a,b,_positive(cooler,"conductance_W_K"))
        current = _value(cooler,"current_A")
        tecs.append((a,b,_positive(cooler,"seebeck_V_K")*current,
                     current**2*_positive(cooler,"resistance_ohm")))
    sink = (film+rad)>0
    for i,*_ in plates:
        sink[i] = True
    count, labels = connected_components(g,directed=False)
    if len(set(labels[sink])) != count:
        raise ValueError("Every thermal component needs a path to ambient or a cold plate.")

    rows, axis, history, results = [], [], [], {}
    max_balance, max_iterations = 0., 0
    time = 0.
    if transient:
        history.append(temp.copy())
        axis.append(time)
    for mode in modes:
        _fields(mode,"name power_W voltage_V frequency_Hz irradiance_W_m2 flow_scale inlet_C duration_s")
        name = _label(mode["name"])
        if name in results:
            raise ValueError("Use distinct mode names.")
        if transient:
            duration = _positive(mode,"duration_s")
            steps = math.ceil(duration/step)
            dt = duration/steps
        else:
            if "duration_s" in mode:
                raise ValueError("A duration requires dt_s.")
            steps, dt = 1, 1.
        if len(rows)+steps > 5000:
            raise ValueError("At most 5000 thermal steps.")
        watts = mode.get("power_W",{})
        if not isinstance(watts,dict) or set(watts)-set(nodes):
            raise ValueError("Assign power_W by known node names.")
        demand = np.array([_value(watts,k,0) for k in names])
        if switched.any() or "voltage_V" in mode or "frequency_Hz" in mode:
            demand += switched*_value(mode,"voltage_V")**2*_value(mode,"frequency_Hz")
        sun = solar*_value(mode,"irradiance_W_m2",0)
        storage = cap/dt if transient else np.zeros(n)
        matrix = g+np.diag(film+storage)
        forcing = sun+film*ambient+rad*(ambient+K)**4
        active = []
        scale = _value(mode,"flow_scale",1,low=1e-15)
        if not plates and ("flow_scale" in mode or "inlet_C" in mode):
            raise ValueError("Flow and inlet settings require cold plates.")
        for i,ua,rate,inlet in plates:
            rate *= scale
            inlet = _temp(mode,"inlet_C",inlet)
            coefficient = -rate*math.expm1(-ua/rate)
            matrix[i,i] += coefficient
            forcing[i] += coefficient*inlet
            active.append((i,coefficient,inlet,rate))
        for a,b,pump,joule in tecs:
            matrix[a,a] += pump
            matrix[b,b] -= pump
            forcing[a] += joule/2-pump*K
            forcing[b] += joule/2+pump*K
        if tecs and np.linalg.eigvalsh(matrix)[0] <= 0:
            raise ValueError("Thermoelectric heat rejection is insufficient for stable operation.")
        start = len(history)
        for j in range(steps):
            old = temp if transient else np.full(n,ambient)
            temp,power,fractions,iterations = _equilibrium(matrix,forcing+storage*old,rad,old,commands,demand)
            rejected = float(film@(temp-ambient))
            radiation = float(rad@((temp+K)**4-(ambient+K)**4))
            peltiers = sum(joule+pump*(temp[b]-temp[a]) for a,b,pump,joule in tecs)
            removed = [coef*(temp[i]-tin) for i,coef,tin,rate in active]
            stored = float(storage@(temp-old))
            balance = power.sum()+sun.sum()+peltiers-rejected-radiation-sum(removed)-stored
            if not np.isfinite(balance) or abs(balance)>1e-6*max(1.,power.sum()+sun.sum()+abs(peltiers)):
                raise ValueError("Thermal energy balance failed.")
            max_balance = max(max_balance,float(abs(balance)))
            max_iterations = max(max_iterations,iterations)
            time += dt
            history.append(temp.copy())
            axis.append(time)
            row = dict(mode=name, demand_W=demand.sum(), applied_W=power.sum(), solar_W=sun.sum(),
                       cooler_input_W=peltiers, ambient_W=rejected, radiation_W=radiation,
                       cold_plate_W=sum(removed), stored_W=stored, balance_W=balance, iterations=iterations)
            for i,key in enumerate(names):
                row["temperature_C_"+key] = temp[i]
                row["power_W_"+key] = power[i]
            for i,sensor,limit,*_ in commands:
                row["sensor_C_"+names[i]] = temp[sensor]
                row["error_K_"+names[i]] = temp[sensor]-limit
                row["fraction_"+names[i]] = fractions[i]
            for k,(_,_,tin,rate) in enumerate(active):
                row[f"outlet_C_{k+1}"] = tin+removed[k]/rate
            rows.append(row)
        peaks = np.max(history[start:],axis=0)
        results[name] = dict(peak_C=float(peaks.max()),requested_W=float(demand.sum()),final_applied_W=float(power.sum()),
                             final_C=dict(zip(names,map(float,temp))),
                             limits_met=all(bool(peaks[i]<=limit) for i,limit in limits.items()) if limits else None)
    values = np.array(history)
    peaks = values.max(axis=0)
    margins = {names[i]:float(limit-peaks[i]) for i,limit in limits.items()}
    result = dict(peak_C=float(peaks.max()),peak_node=names[peaks.argmax()],
                  sensor_priority=sorted(names,key=lambda name:-peaks[names.index(name)]),
                  node_peaks_C=dict(zip(names,map(float,peaks))),limit_margin_K=margins,
                  exceeded_limits=sum(m<0 for m in margins.values()),max_balance_error_W=max_balance,
                  max_iterations=max_iterations,modes=results,assumptions=spec,
                  warnings=["Lumped isothermal nodes and prescribed cooling. No geometry, fluid solve or measured validation."])
    if out is not None:
        out = Path(out)
        out.mkdir(exist_ok=True,parents=True)
        xunit = "s" if transient else "mode"
        xkey = "time_s" if transient else "mode_number"
        with (out/"thermal.csv").open("w",newline="",encoding="utf8") as stream:
            writer = csv.DictWriter(stream,fieldnames=[xkey,*rows[0]])
            writer.writeheader()
            for x,row in zip(axis[-len(rows):],rows):
                writer.writerow({xkey:x,**row})
        charts = []
        if len(axis)>1:
            for k in range(0,n,8):
                charts.append(dict(name="Node temperatures",x=axis,xunit=xunit,yunit="deg C",
                    lines={names[i]:values[:,i] for i in range(k,min(k+8,n))}))
        if len(rows)>1:
            def chart(title,unit,keys):
                charts.append(dict(name=title,x=axis[-len(rows):],xunit=xunit,yunit=unit,
                                   lines={key:[r[key] for r in rows] for key in keys}))
            chart("Power and cooling","W",["demand_W","applied_W","solar_W","cooler_input_W","ambient_W","radiation_W","cold_plate_W","stored_W"])
            for k in range(0,len(commands),8):
                for key,unit in [("fraction_","fraction"),("error_K_","K")]:
                    chart("Power control",unit,[key+names[c[0]] for c in commands[k:k+8]])
        report.render(out/"report.html","Package thermal network",result,charts)
    return result
