"""Switched synchronous buck, sampled remote sense and a thermal RC state."""
import csv
import math
from pathlib import Path

from . import board, report


def _number(x, minimum=None):
    if type(x) not in (int, float) or not math.isfinite(x) or (minimum is not None and x < minimum):
        raise ValueError("Invalid co-simulation value")
    return float(x)


def _positive(x):
    if _number(x) <= 0:
        raise ValueError("Expected positive circuit parameters")
    return float(x)


def _path(spec):
    if "layout" not in spec:
        return _number(spec.get("loop_ohm", 0), 0), {}, []
    if "loop_ohm" in spec:
        raise ValueError("Choose layout extraction or lumped loop_ohm")
    layout = spec["layout"]
    dc = board.solve(dict(layout, fields=False,
                          source=dict(layout["source"], voltage_V=1.),
                          loads=[dict(layout["sink"], name="sense", current_A=1.)]))
    if max(dc["checks"].values()) > 1e-6:
        raise ValueError("Unreliable DC extraction")
    return _number(dc["loop_ohm"], 0), dc["board"], dc["warnings"]


def solve(spec, out=None):
    vin, ref, freq, inductance, capacitance, theta, mass, adc = [
        _positive(spec[k]) for k in ("input_V", "target_V", "switch_Hz", "L_H", "C_F",
                                     "thermal_K_W", "thermal_J_K", "adc_step_V")]
    kp, ki, ron, alpha = [_number(spec[k], 0) for k in
                          ("kp_per_V", "ki_per_V_s", "on_ohm", "tempco_per_K")]
    ticks, cycles = spec["ticks"], spec["cycles"]
    refine = spec.get("substeps", 1)
    if (type(ticks) != int or type(cycles) != int or ticks < 2 or cycles < 1
            or type(refine) != int or refine < 1 or ticks*cycles*refine > 200000 or ticks*cycles > 50000):
        raise ValueError("Check cycles, ticks and substeps. Maximum 50000 ticks and 200000 integration steps")
    loads = {}
    for start, value in spec["load_steps"]:
        if type(start) != int or not 0 <= start < cycles or start in loads:
            raise ValueError("Use distinct zero-based load change cycles")
        loads[start] = _positive(value)
    if 0 not in loads:
        raise ValueError("Specify the cycle zero load")
    loop, layout, warnings = _path(spec)
    ambient = _number(spec["ambient_C"])
    i = _number(spec.get("initial_A", 0))
    v = _number(spec.get("initial_V", 0))
    dt = 1/(freq*ticks*refine)
    a, b = dt/(2*inductance), dt/(2*capacitance)
    cooling = -math.expm1(-dt/(theta*mass))
    integral = 0.
    rise = 0.
    source = conduction = delivered = distribution = 0.
    initial = (inductance*i*i + capacitance*v*v)/2
    samples = []
    if dt > .1*math.sqrt(inductance*capacitance):
        warnings.append("Coarse LC resolution. Check time-step convergence.")
    for cycle in range(cycles):
        if cycle in loads:
            load = loads[cycle]
        g = 1/(loop+load)
        # Sample remote voltage after the load update, before the PWM edge.
        sense = round(v*load*g/adc)*adc
        error = ref-sense
        command = ref/vin+kp*error+integral
        duty = min(1., max(0., command))
        high = round(duty*ticks)
        if (0 <= command <= 1 or (command-duty)*error < 0):
            integral += ki*error/freq
        for step in range(ticks*refine):
            tick = step//refine
            drive = vin if tick < high else 0.
            r = ron*(1+alpha*rise)
            # Implicit midpoint of L di/dt = drive - R i - v and C dv/dt = i - g v.
            mid_i = ((i+a*drive)*(1+b*g)-a*v)/((1+a*r)*(1+b*g)+a*b)
            mid_v = (v+b*mid_i)/(1+b*g)
            loss = r*mid_i**2
            source += dt*drive*mid_i
            conduction += dt*loss
            delivered += dt*load*(mid_v*g)**2
            distribution += dt*loop*(mid_v*g)**2
            if step % refine == 0:
                samples.append((1e6*dt*refine*(cycle*ticks+tick), v, v*g*load, i, ambient+rise,
                                high/ticks, sense, drive, load))
            i, v = 2*mid_i-i, 2*mid_v-v
            rise += cooling*(theta*loss-rise)
    duration = cycles/freq
    samples.append((duration*1e6, v, v*g*load, i, ambient+rise, high/ticks, sense, drive, load))
    time, local, remote, current, temp, pwm, measured, _, _ = zip(*samples)
    stored = (inductance*i*i+capacitance*v*v)/2-initial
    residual = source-conduction-delivered-distribution-stored
    warnings.append("Ideal synchronous PWM with reverse current. Only switch conduction heats a shared thermal node. "
                    "Single resistive load path. No dead time, switching loss, layout reactance or protection.")
    result = dict(headline=f"{remote[-1]:.4g} V final remote voltage",
                  final_V=remote[-1], final_A=i, final_C=temp[-1], peak_sampled_C=max(temp),
                  peak_sampled_V=max(remote), loop_ohm=loop, layout_extraction=layout,
                  input_J=source, switch_J=conduction, layout_J=distribution, load_J=delivered,
                  stored_change_J=stored, energy_error_J=residual, assumptions=spec, warnings=warnings)
    if out:
        out = Path(out)
        out.mkdir(exist_ok=True, parents=True)
        with (out/"transient.csv").open("w", encoding="utf8", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(["time_us","local_V","remote_V","inductor_A","junction_C",
                             "duty","adc_V","switch_V","load_ohm"])
            writer.writerows(samples)
        charts = [dict(name=name, x=time, xunit="us", yunit=unit, lines=lines)
                  for name, unit, lines in [
                      ("Voltage", "V", {"Local":local, "Remote":remote, "ADC":measured}),
                      ("Inductor", "A", {"Current":current}),
                      ("Controller", "fraction", {"PWM":pwm}),
                      ("Switch pair", "C", {"Junction":temp})]]
        report.render(out/"report.html", "Remote-sense buck co-simulation", result, charts)
    return result
