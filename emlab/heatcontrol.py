"""Layered thermal diffusion with sampled, quantized power control."""
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import splu

from . import circuit, report
from .materials import _number


def _pos(obj,key):
    return _number(obj,key,minimum=1e-15)


def _temp(obj,key):
    return _number(obj,key,minimum=-273.14)


def solve(spec,out=None):
    nx,ny = spec["cells"]
    layers = spec["layers"]
    nz = len(layers)
    steps = spec["steps"]
    if any(type(k)!=int or k<1 for k in (nx,ny,nz,steps)):
        raise ValueError("Use positive integer grid counts and steps")
    n = nx*ny*nz
    if n>5000 or steps>20000 or n*steps>4000000:
        raise ValueError("Reduce cell or step count")
    dt = _pos(spec,"dt_s")
    pitch = _pos(spec,"pitch_mm")*.001
    area = pitch**2
    h = _pos(spec,"base_h_W_m2K")
    ambient = _temp(spec,"ambient_C")
    start = _temp(spec,"initial_C") if "initial_C" in spec else ambient
    thick = [_pos(a,"thickness_mm")*.001 for a in layers]
    k = [_pos(a,"k_W_mK") for a in layers]
    capacity = np.repeat([thick[z]*area*_pos(a,"capacity_J_m3K") for z,a in enumerate(layers)],nx*ny)

    def index(cell):
        if len(cell)!=3 or any(type(i)!=int or not 0<=i<size for i,size in zip(cell,(nx,ny,nz))):
            raise ValueError("Invalid [x,y,z] cell")
        return cell[0]+nx*(cell[1]+ny*cell[2])

    rows,cols,values = [],[],[]
    base = np.zeros(n)
    base[:nx*ny] = area/(1/h+thick[0]/(2*k[0]))
    def connect(i,j,g):
        rows.extend([i,j,i,j])
        cols.extend([i,j,j,i])
        values.extend([g,g,-g,-g])
    for i in range(n):
        z = i//(nx*ny)
        if i%nx+1<nx:
            connect(i,i+1,k[z]*thick[z])
        if i//nx%ny+1<ny:
            connect(i,i+nx,k[z]*thick[z])
        if z+1<nz:
            connect(i,i+nx*ny,area/(thick[z]/(2*k[z])+thick[z+1]/(2*k[z+1])))
    g = coo_matrix((values,(rows,cols)),shape=(n,n)).tocsc()
    factor = splu((g+diags(base+capacity/dt)).tocsc())

    def power_map(entries):
        p = np.zeros(n)
        for entry in entries:
            p[index(entry["cell"])] += _number(entry,"watts")
        return p

    maps = np.array([power_map(a) for a in spec["maps"]])
    if not 2<=len(maps)<=64 or not np.all(np.diff(maps.sum(axis=1))>0):
        raise ValueError("Supply two to 64 maps in strictly increasing total power order")
    sensors = [index(cell) for cell in spec["sensors"]]
    if not sensors or len(set(sensors))!=len(sensors):
        raise ValueError("Supply distinct temperature sensors")
    limit = _temp(spec,"trip_C")
    reset = _temp(spec,"reset_C")
    target = _temp(spec,"target_C")
    if not target<=reset<limit:
        raise ValueError("Require target <= reset < trip")
    kp,ki,kd = [_number(spec,key) for key in ("kp_per_K","ki_per_K_s","kd_s_K")]
    integral = _number(spec,"bias",.5,maximum=1)
    old = start
    rise = np.full(n,start-ambient)
    latched = False
    heat = removed = 0.
    maxima = rise.copy()
    samples = []
    counts = np.zeros(len(maps),int)
    trips = 0
    for i in range(steps):
        measured = ambient+max(rise[sensors])
        if measured>=limit and not latched:
            latched = True
            trips += 1
        elif measured<=reset:
            latched = False
        error = target-measured
        u = integral+kp*error-kd*(measured-old)/dt
        old = measured
        if latched:
            choice = 0
        else:
            choice = int(np.floor(.5+(len(maps)-1)*np.clip(u,0,1)))
            if 0<=u<=1 or (u>1 and error<0) or (u<0 and error>0):
                integral = np.clip(integral+ki*error*dt,0,1)
        counts[choice] += 1
        p = maps[choice]
        rise = factor.solve(capacity/dt*rise+p)
        maxima = np.maximum(maxima,rise)
        heat += p.sum()*dt
        removed += dt*(base@rise)
        samples.append(((i+1)*dt,choice,p.sum(),int(latched),measured,ambient+max(rise[sensors]),ambient+rise.max()))
    data = dict(zip(["end_s","map","power_W","tripped","sense_start_C","sense_end_C","hotspot_C"],zip(*samples)))
    stored = capacity@(rise-(start-ambient))
    idx = int(maxima.argmax())
    result = dict(headline=f"{ambient+maxima.max():.3f} C peak, {trips} trips",
                  peak_C=float(ambient+maxima.max()), peak_cell=[idx%nx,idx//nx%ny,idx//(nx*ny)],
                  final_C=(ambient+rise).reshape(nz,ny,nx).tolist(), trip_count=trips,
                  steps_per_map=counts.tolist(), supplied_J=float(heat), removed_J=float(removed),
                  energy_error_J=float(heat-removed-stored), assumptions=spec,
                  warnings=["Sampled feedback on selected cells only. Unobserved cells may exceed trip temperature.",
                            "Backward Euler, constant thermal properties and base cooling only. Check time and spatial refinement."])
    if out:
        out = Path(out)
        out.mkdir(parents=True,exist_ok=True)
        circuit._write(out/"transient.csv",data)
        report.render(out/"report.html","Thermal power-map control",result,[
            dict(name="End temperature",x=data["end_s"],xunit="s",yunit="C",
                 lines={"Sensor maximum":data["sense_end_C"],"All cells":data["hotspot_C"]}),
            dict(name="Applied power",x=data["end_s"],xunit="s",yunit="W",lines={"Power":data["power_W"]}),
            dict(name="Map selection",x=data["end_s"],xunit="s",yunit="index",lines={"Map":data["map"]})])
    return result
