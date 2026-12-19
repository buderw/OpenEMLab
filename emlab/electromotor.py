"""Sinusoidal air-gap machine, coupled winding and rotor motion."""
from pathlib import Path
import csv
import numpy as np
from . import report


def _num(x,low,high):
    if type(x) not in (int,float) or not low<=x<=high:
        raise ValueError("Invalid machine parameter")
    return float(x)


def characterize(samples,temperature):
    """Fit V = I (R25 + slope (T - 25)) without division by measured current."""
    data=np.array(samples,float)
    if (data.ndim!=2 or data.shape[1]!=3 or not 3<=len(data)<=5000
            or not np.isfinite(data).all()):
        raise ValueError("Provide finite [degC, A, V] rows")
    t,i,v=data.T
    if not min(t)<=temperature<=max(t) or np.any(i*v<0):
        raise ValueError("Check passive switch polarity and characterization temperature range")
    matrix=np.column_stack([i,i*(t-25)])
    coeff,_,rank,_=np.linalg.lstsq(matrix,v,rcond=None)
    r25,slope=coeff
    if rank!=2 or min(r25+slope*(t-25))<=0:
        raise ValueError("Use multiple temperatures and positive on-state resistance")
    return dict(intercept_25_ohm=float(r25),slope_ohm_K=float(slope),
                on_ohm=float(r25+slope*(temperature-25)),
                fit_rms_V=float(np.sqrt(np.mean((matrix@coeff-v)**2))),
                current_range_A=[float(min(i)),float(max(i))])


def solve(spec,out=None):
    switch=characterize(spec["switch_samples"],_num(spec["switch_C"],-273,1e4))
    radius=_num(spec["radius_mm"],.001,1e5)/1000
    length=_num(spec["length_mm"],.001,1e5)/1000
    peak=_num(spec["peak_gap_T"],1e-9,100)
    turns=_num(spec["active_turns"],1,1e6)
    poles=spec["pole_pairs"]
    if type(poles)!=int or not 1<=poles<=64:
        raise ValueError("Use 1 to 64 pole pairs")
    L=_num(spec["inductance_H"],1e-12,1e4)
    R=_num(spec["winding_ohm"],1e-12,1e8)
    J=_num(spec["inertia_kg_m2"],1e-15,1e9)
    drag=_num(spec["viscous_Nm_s"],0,1e9)
    amps=_num(spec.get("initial_A",0),-1e6,1e6)
    speed=_num(spec.get("initial_rad_s",0),-1e8,1e8)
    angle=0.
    step=_num(spec["step_s"],1e-12,1e3)
    drive=spec["drive"]
    if not drive or any(type(row.get("steps"))!=int or row["steps"]<1 for row in drive):
        raise ValueError("Expected positive integer drive steps")
    if not 2<=sum(row["steps"] for row in drive)<=50000:
        raise ValueError("Use 2 to 50000 steps")

    # Rotor magnet harmonic and synchronous axial sheet. The positive
    # half-waves carry active_turns times winding current in total.
    theta=np.linspace(0,2*np.pi,32*poles,endpoint=False)
    mode=np.cos(poles*theta)
    br=peak*mode
    sheet=turns/(2*radius)*mode
    constant=float(2*np.pi*radius**2*length*np.mean(br*sheet))
    rs=2*switch["on_ohm"]
    a=L/step+(R+rs)/2
    b=J/step+drag/2
    det=a*b+constant**2/4
    history=[(0.,amps,speed,angle,constant*amps,constant*speed)]
    baseline=(L*amps**2+J*speed**2)/2
    source=copper=bridge=load=friction=0.
    for segment in drive:
        volts=_num(segment["voltage_V"],-1e8,1e8)
        torque=_num(segment["load_Nm"],-1e9,1e9)
        for _ in range(segment["steps"]):
            # Solve both implicit midpoint equations with reciprocal coupling.
            u=amps*L/step+volts/2
            v=speed*J/step-torque/2
            im=(b*u-constant*v/2)/det
            wm=(a*v+constant*u/2)/det
            source+=volts*im*step
            copper+=R*im**2*step
            bridge+=rs*im**2*step
            load+=torque*wm*step
            friction+=drag*wm**2*step
            angle+=wm*step
            amps,speed=2*im-amps,2*wm-speed
            history.append((len(history)*step,amps,speed,angle,constant*amps,constant*speed))
    stored=(L*amps**2+J*speed**2)/2-baseline
    residual=source-copper-bridge-load-friction-stored
    t,current,omega,phi,torque,emf=np.array(history).T
    warnings=["Prescribed sinusoidal radial field, perfect commutation and a fixed switch temperature. No saturation, end effects, iron loss or switching transients.",
              "Load torque is signed and can drive the rotor in reverse. Check convergence under time refinement."]
    if max(abs(current))>max(abs(x) for x in switch["current_range_A"]):
        warnings.append("Current exceeds the characterized magnitude range.")
    rate=np.linalg.eigvals([[-(R+rs)/L,-constant/L],[constant/J,-drag/J]])
    if step*max(abs(rate))>.25:
        warnings.append("Step is large relative to an electromechanical pole. Refine before using peaks.")
    result=dict(headline=f"{speed:.4g} rad/s final speed",torque_constant_Nm_A=constant,
                final_rad_s=speed,final_A=amps,final_angle_rad=angle,
                peak_abs_A=float(max(abs(current))),source_J=source,bridge_J=bridge,
                winding_J=copper,friction_J=friction,load_J=load,stored_change_J=stored,
                energy_error_J=residual,switch=switch,assumptions=spec,warnings=warnings)
    if out:
        out=Path(out)
        out.mkdir(parents=True,exist_ok=True)
        with (out/"transient.csv").open("w",encoding="utf8",newline="") as stream:
            writer=csv.writer(stream)
            writer.writerow(["time_s","current_A","speed_rad_s","angle_rad","torque_Nm","back_emf_V"])
            writer.writerows(history)
        charts=[dict(name=name,x=t,xunit="s",yunit=unit,lines={name:line})
                for name,unit,line in [("Winding","A",current),("Rotor","rad/s",omega),
                                       ("Torque","Nm",torque),("Back EMF","V",emf)]]
        charts.append(dict(name="Gap field at fixed stator angles",x=np.rad2deg(theta),xunit="deg",
                           yunit="T",lines={"Initial":br,"Final":peak*np.cos(poles*(theta-angle))}))
        report.render(out/"report.html","Synchronous machine",result,charts)
    return result
