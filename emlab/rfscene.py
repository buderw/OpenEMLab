"""Moving scalar radio channels with finite specular panels."""
from pathlib import Path
import csv
import numpy as np
from . import report

C = 299792458.


def _num(v,lo,hi):
    if type(v) not in (float,int) or not lo<=v<=hi:
        raise ValueError("RF scene parameter outside range")
    return v


def _xyz(v):
    if not isinstance(v,list) or len(v)!=3:
        raise ValueError("Expected XYZ vector")
    return np.array([_num(x,-1e6,1e6) for x in v],float)


def _antenna(a,t):
    name=a["name"]
    if not isinstance(name,str) or not name.strip():
        raise ValueError("Name each antenna")
    positions=_xyz(a["xyz_m"])+t[:,None]*_xyz(a.get("velocity_m_s",[0,0,0]))
    power=_num(a.get("cosine_order",0),0,100)
    axis=_xyz(a.get("axis",[0,0,1]))
    if np.linalg.norm(axis)<1e-12:
        raise ValueError("Zero antenna axis")
    return name,positions,axis/np.linalg.norm(axis),power


def _gain(a,direction):
    n=a[3]
    return 2*(n+1)*np.clip(a[2]@direction,0,1)**n if n else 1.


def _panel(obj):
    low,high=map(_xyz,(obj["low_m"],obj["high_m"]))
    axes=np.flatnonzero(low==high)
    if len(axes)!=1 or np.any(low>high):
        raise ValueError("Use two ordered corners of an axis-aligned rectangle")
    magnitude=_num(obj["magnitude"],0,1)
    phase=_num(obj["phase_deg"],-360,360)
    return low,high,axes[0],magnitude*np.exp(1j*np.deg2rad(phase))


def _hit(a,b,panel):
    low,high,i,_=panel
    if (a[i]-low[i])*(b[i]-low[i])>=0:
        return None
    point=a+(b-a)*((low[i]-a[i])/(b[i]-a[i]))
    point[i]=low[i]
    if np.all((low<=point)&(point<=high)):
        return point
    return None


def _paths(a,b,panels):
    if np.linalg.norm(a-b)<1e-9:
        raise ValueError("Coincident antennas")
    for low,high,_,_ in panels:
        if any(np.all((low<=p)&(p<=high)) for p in (a,b)):
            raise ValueError("Antenna lies on a panel")
    if all(_hit(a,b,p) is None for p in panels):
        yield b-a,a-b,np.linalg.norm(b-a),1.
    for j,panel in enumerate(panels):
        low,_,axis,gamma=panel
        if not gamma:
            continue
        image=a.copy()
        image[axis]=2*low[axis]-a[axis]
        corner=_hit(image,b,panel)
        if corner is not None and all(_hit(a,corner,p) is None and _hit(corner,b,p) is None
                                      for i,p in enumerate(panels) if i!=j):
            yield corner-a,corner-b,np.linalg.norm(image-b),gamma


def solve(spec,out=None):
    times=np.array([_num(t,0,1e5) for t in spec["times_s"]])
    if not 2<=len(times)<=4096 or np.any(np.diff(times)<=0):
        raise ValueError("Use 2 to 4096 increasing time samples")
    panels=list(map(_panel,spec.get("panels",[])))
    tx=[_antenna(a,times) for a in spec["transmitters"]]
    rx=[_antenna(a,times) for a in spec["receivers"]]
    size=len(tx)*len(rx)*len(times)
    if not size or size*(1+len(panels))**2>250000 or size>50000:
        raise ValueError("Check antenna counts and scene size")
    if len({a[0] for a in tx+rx})!=len(tx)+len(rx):
        raise ValueError("Antenna names must be unique")
    density=np.zeros((len(rx),len(times)))
    power=np.zeros_like(density)
    rows=[]
    shortest=np.inf
    for source,config in zip(tx,spec["transmitters"]):
        hz=_num(config["frequency_hz"],1,1e12)
        wavelength=C/hz
        watts=_num(config["power_W"],0,1e9)
        for j,target in enumerate(rx):
            for i,t in enumerate(times):
                field=channel=0j
                lengths=[]
                a,b=source[1][i],target[1][i]
                for start,end,length,gamma in _paths(a,b,panels):
                    gt=_gain(source,start/np.linalg.norm(start))
                    gr=_gain(target,end/np.linalg.norm(end))
                    wave=gamma*np.exp(-2j*np.pi*length/wavelength)*np.sqrt(gt)/length
                    field+=wave
                    channel+=wave*wavelength*np.sqrt(gr)/(4*np.pi)
                    lengths.append(length)
                    shortest=min(shortest,length/wavelength)
                s=watts*abs(field)**2/(4*np.pi)
                received=watts*abs(channel)**2
                density[j,i]+=s
                power[j,i]+=received
                rows.append([t,source[0],target[0],hz,*a,*b,len(lengths),
                             min(lengths)/C if lengths else None,channel.real,channel.imag,received,s])
    peak=float(density.max())
    warnings=["Coherent scalar paths per transmitter, independent transmitters. Opaque stationary panels, one reflection. No diffraction, polarization or near fields.",
              "Equivalent sampled power density uses scalar field magnitude. No exposure or compliance assessment."]
    if shortest<10:
        warnings.append("A path is shorter than ten wavelengths. Check far-field validity.")
    result=dict(headline=f"{peak:.4g} W/m2 peak equivalent density",peak_W_m2=peak,
                mean_W_m2=float(density.mean()),p95_W_m2=float(np.percentile(density,95)),
                peak_received_W=float(power.max()),channels=len(rows),
                blocked_samples=sum(r[10]==0 for r in rows),warnings=warnings,assumptions=spec)
    if out:
        out=Path(out)
        out.mkdir(parents=True,exist_ok=True)
        with (out/"sweep.csv").open("w",newline="",encoding="utf8") as stream:
            w=csv.writer(stream)
            w.writerow("time_s tx rx frequency_hz tx_x_m tx_y_m tx_z_m rx_x_m rx_y_m rx_z_m paths first_s H_real H_imag received_W equivalent_W_m2".split())
            w.writerows(rows)
        report.render(out/"report.html","Moving radio links",result,[
            dict(name=name,x=times,xunit="s",yunit=unit,lines={a[0]:v for a,v in zip(rx,y)})
            for name,unit,y in [("Aggregate received power","W",power),("Equivalent density","W/m2",density)]])
    return result
