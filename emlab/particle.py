"""Nonrelativistic test particle in prescribed fields, with staggered Yee data replay."""
from pathlib import Path
import meshio
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.constants import c, mu_0
from . import circuit, report
from .materials import _number


def _vector(value):
    x=np.asarray(value,float)
    if x.shape!=(3,) or not np.isfinite(x).all():
        raise ValueError("Expected a finite XYZ vector.")
    return x


def _yee(source):
    path=Path(source)
    if path.suffix.lower()!=".csv" or path.stat().st_size>64*1024**2:
        raise ValueError("Expected an FDTD fields CSV.")
    with path.open(encoding="utf-8-sig") as stream:
        if stream.readline().strip()!="time_s,x_mm,E_V_m,H_half_step_A_m":
            raise ValueError("Use fields.csv from the FDTD study.")
        data=np.genfromtxt(stream,delimiter=",",ndmin=2)
    times=np.unique(data[:,0])
    x=np.unique(data[:,1])*.001
    if len(times)<2 or len(x)<3 or data.shape!=(len(times)*len(x),4):
        raise ValueError("Incomplete field grid.")
    t,coords,e,h=data.reshape(len(times),len(x),4).transpose(2,0,1)
    dx=x[1]-x[0]
    if (not np.all(t==times[:,None]) or not np.all(coords*.001==x)
            or not np.allclose(np.diff(x),dx,atol=0) or not np.isfinite(data[:,:3]).all()
            or not np.isfinite(h[:,:-1]).all() or not np.isnan(h[:,-1]).all()):
        raise ValueError("Check FDTD ordering, values and uniform spacing.")
    # FDTD uses dt = dx/c. Only snapshots are available, separated by many steps.
    electric=RegularGridInterpolator((times,x),e)
    magnetic=RegularGridInterpolator((times+.5*dx/c,x[:-1]+.5*dx),h[:,:-1]*mu_0)

    def sample(time,at):
        return electric((time,at)).item(),magnetic((time,at)).item()
    return sample


def solve(spec,out=None):
    q=_number(spec,"charge_C",minimum=-1e10,maximum=1e10)
    mass=_number(spec,"mass_kg",minimum=1e-40)
    dt=_number(spec,"dt_s",minimum=1e-30)
    n=spec["steps"]
    if type(n)!=int or not 2<=n<=20000:
        raise ValueError("Use 2 to 20000 steps.")
    time=_number(spec,"start_s",0)+np.arange(n+1)*dt
    x=np.zeros((n+1,3))
    v=np.zeros_like(x)
    x[0]=_vector(spec["position_m"])
    v[0]=_vector(spec["velocity_m_s"])
    electric=_vector(spec.get("electric_V_m",[0,0,0]))
    magnetic=_vector(spec.get("magnetic_T",[0,0,0]))
    sample=_yee(spec["file"]) if "file" in spec else None
    work=0.
    angle=0.
    for i in range(n):
        midpoint=x[i]+v[i]*dt/2
        e,b=electric.copy(),magnetic.copy()
        if sample:
            ey,bz=sample(time[i]+dt/2,midpoint[0])
            e[1]+=ey
            b[2]+=bz
        kick=e*q*dt/(2*mass)
        turn=b*q*dt/(2*mass)
        angle=max(angle,2*np.linalg.norm(turn))
        if angle>.25:
            raise ValueError("Reduce dt_s to resolve magnetic rotation.")
        # Boris electric half kicks and Cayley rotation preserve magnetic energy.
        u=v[i]+kick
        rotated=u+np.cross(u,turn)
        v[i+1]=u+np.cross(rotated,2*turn/(1+turn@turn))+kick
        x[i+1]=midpoint+v[i+1]*dt/2
        work+=q*(e@(x[i+1]-x[i]))
    speed=np.linalg.norm(v,axis=1)
    if speed.max()>.05*c or not np.isfinite(x).all():
        raise ValueError("Use finite nonrelativistic speeds below 0.05 c.")
    energy=.5*mass*speed**2
    warnings=["Single collisionless test charge. No space charge, scattering, radiation or material interactions."]
    if sample:
        warnings.append("Interpolated FDTD snapshots assume nonmagnetic media. Check temporal and spatial sampling.")
    result=dict(headline=f"{speed.max():.4g} m/s peak speed",peak_speed_m_s=float(speed.max()),
                final_m=x[-1].tolist(),final_m_s=v[-1].tolist(),max_rotation_rad=float(angle),
                work_J=float(work),energy_error_J=float(energy[-1]-energy[0]-work),
                warnings=warnings,assumptions=spec)
    if out:
        out=Path(out)
        out.mkdir(parents=True,exist_ok=True)
        meshio.write_points_cells(out/"trajectories.vtu",x,[("line",np.column_stack([np.arange(n),np.arange(1,n+1)]))],
                                  point_data={"time_s":time,"velocity_m_s":v,"kinetic_J":energy})
        circuit._write(out/"transient.csv",dict(time_s=time,x_m=x[:,0],y_m=x[:,1],z_m=x[:,2],
                                               vx_m_s=v[:,0],vy_m_s=v[:,1],vz_m_s=v[:,2],kinetic_J=energy))
        report.render(out/"report.html","Particle transport",result,[
            dict(name=name,x=time,xunit="s",yunit=unit,lines=dict(zip("XYZ",values.T)))
            for name,unit,values in [("Position","m",x),("Velocity","m/s",v)]])
    return result
