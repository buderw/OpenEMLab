"""Narrowband finite array synthesis, angular pattern import and link checks."""
import csv
from pathlib import Path

import numpy as np
from scipy.interpolate import RegularGridInterpolator
from . import report

C = 299792458.


def _num(value, lo=-1e12, hi=1e12):
    if isinstance(value,bool) or not isinstance(value,(int,float,np.integer,np.floating)) or not lo <= value <= hi:
        raise ValueError(f"Expected finite value between {lo} and {hi}")
    return float(value)


def _direction(theta, phi):
    t, p = np.broadcast_arrays(np.deg2rad(theta), np.deg2rad(phi))
    return np.stack([np.sin(t)*np.cos(p), np.sin(t)*np.sin(p), np.cos(t)], axis=-1)


def _angles(item):
    return _num(item["theta_deg"], 0, 180), _num(item["phi_deg"], -360, 360) % 360


def _element(spec):
    """Interpolate linear power on a complete rectangular polar/azimuth grid."""
    if not spec:
        return lambda t,p: np.ones(np.broadcast(t,p).shape)
    with Path(spec["file"]).open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.reader(stream)
        if next(reader,None) != ["theta_deg","phi_deg","power_dB"]:
            raise ValueError("Expected theta_deg,phi_deg,power_dB")
        values = {}
        for row in reader:
            t,p,g = map(float,row)
            key = (_num(t,0,180), _num(p,-360,360) % 360)
            power = 10**(_num(g,-300,100)/10)
            if key in values and not np.isclose(power,values[key],atol=0,rtol=1e-8):
                raise ValueError("Conflicting duplicate or azimuth seam")
            values[key] = power
    ts = sorted({k[0] for k in values})
    ps = sorted({k[1] for k in values})
    if len(ts)<3 or ts[0]!=0 or ts[-1]!=180 or len(values)!=len(ts)*len(ps):
        raise ValueError("Expected complete angular grid including both poles and interior samples")
    gain = np.array([[values[t,p] for p in ps] for t in ts])
    for pole in gain[[0,-1]]:
        if not np.allclose(pole,pole[0],atol=0,rtol=1e-8):
            raise ValueError("Power at a pole must be independent of azimuth")
    interp = RegularGridInterpolator((ts,ps+[ps[0]+360]), np.c_[gain,gain[:,0]])
    return lambda t,p: interp((t, (np.asarray(p)-ps[0]) % 360 + ps[0]))


def _layout(spec, wavelength):
    grid = spec["layout"]
    if "positions_mm" in grid:
        if set(grid)!={"positions_mm"}:
            raise ValueError("Do not mix explicit positions and rectangular grid")
        xyz = np.asarray(grid["positions_mm"],float)
    else:
        nx,ny = grid["count"]
        if type(nx)!=int or type(ny)!=int or min(nx,ny)<1 or nx*ny>256:
            raise ValueError("Choose 1..256 elements")
        dx,dy = [_num(v,1e-6) for v in grid["pitch_mm"]]
        xyz = np.array([[dx*x,dy*y,0] for y in range(ny) for x in range(nx)])
    if xyz.ndim!=2 or xyz.shape[1]!=3 or not 1<=len(xyz)<=256 or not np.isfinite(xyz).all():
        raise ValueError("Expected 1..256 finite xyz positions")
    if len(np.unique(xyz,axis=0))!=len(xyz):
        raise ValueError("Duplicate antenna positions")
    xyz = (xyz-xyz.mean(axis=0))*.001
    t,p = _angles(spec["steer"])
    phase = np.asarray(spec.get("phase_offset_deg",np.zeros(len(xyz))),float)
    amp = np.asarray(spec.get("amplitude",np.ones(len(xyz))),float)
    if (amp.shape!=phase.shape or amp.shape!=(len(xyz),) or not np.isfinite([amp,phase]).all()
            or np.any(amp<0) or not amp.max()>0):
        raise ValueError("Provide one finite phase and nonnegative weight per element with nonzero drive")
    phase = phase - 360*(xyz@_direction(t,p))/wavelength
    bits = spec.get("phase_bits",0)
    if type(bits)!=int or not 0<=bits<=16:
        raise ValueError("Use 0..16 phase quantization bits")
    if bits:
        step = 360/(2**bits)
        phase = np.rint(phase/step)*step
    return xyz, (amp/amp.max())*np.exp(1j*np.deg2rad(phase))


def _path(item, wavelength):
    d = _num(item["distance_m"],1e-12)
    loss = 20*np.log10(4*np.pi*d/wavelength)
    edge = item.get("edge")
    diffraction = 0.
    if edge is not None:
        a = _num(edge["from_tx_m"])
        if not 0<a<d:
            raise ValueError("Place edge strictly between terminals")
        v = _num(edge["height_above_los_m"])*np.sqrt(2*d/(wavelength*a*(d-a)))
        if v>-.78:
            diffraction = 6.9+20*np.arcsinh(v-.1)/np.log(10)
    return float(loss), float(diffraction)


def _db(x):
    return 10*np.log10(np.maximum(1e-30,x))


def solve(spec,out=None):
    wavelength = C/_num(spec["frequency_Hz"],1,1e13)
    xyz,weights = _layout(spec,wavelength)
    element = _element(spec.get("element"))
    efficiency = _num(spec["efficiency"],1e-12,1)
    tx = _num(spec["tx_dBm"],-200,150)
    step = spec.get("step_deg",3)
    if type(step)!=int or not 1<=step<=10 or 180%step:
        raise ValueError("Use an integer angular step of 1..10 degrees dividing 180")
    diameter = float(np.linalg.norm(xyz[:,None]-xyz,axis=2).max())
    warnings = ["Scalar identical element powers, no mutual coupling or polarization. "
                "Total accepted power and aggregate efficiency set absolute gain."]
    if np.deg2rad(step)*max(1,diameter/wavelength)>.1:
        warnings.append("Aperture may be undersampled. Repeat with a finer angular grid.")

    def power(theta,phi):
        u = _direction(theta,phi)
        flat = u.reshape(-1,3)
        values = np.empty(len(flat))
        for i in range(0,len(flat),2048):
            phase = (2j*np.pi/wavelength)*(flat[i:i+2048]@xyz.T)
            values[i:i+2048] = abs(np.exp(phase)@weights)**2
        return values.reshape(u.shape[:-1])*element(theta,phi)

    ts = np.arange(0,181,step)
    ps = np.arange(0,360,step)
    raw = power(ts[:,None],ps)
    raw[[0,-1]] = raw[[0,-1],:1]
    edges = np.r_[0,(ts[1:]+ts[:-1])/2,180]
    area = -np.diff(np.cos(np.deg2rad(edges)))/2
    mean = float(area@raw.mean(axis=1))
    if not np.isfinite(mean) or mean<=0:
        raise ValueError("No resolved radiation on this angular grid")
    gain = _db(raw*efficiency/mean)
    ti,pi = np.unravel_index(gain.argmax(),gain.shape)
    t,p = _angles(spec["steer"])
    requested = float(_db(power(t,p)*efficiency/mean))
    peak = float(gain[ti,pi])
    far = max(2*diameter**2/wavelength,2*wavelength)
    result = dict(headline=f"{peak:.2f} dBi sampled peak",elements=len(xyz),peak_gain_dBi=peak,
                  peak_theta_deg=int(ts[ti]),peak_phi_deg=int(ps[pi]),target_gain_dBi=requested,
                  peak_eirp_dBm=tx+peak,far_screen_m=far,positions_mm=(1000*xyz).tolist(),
                  amplitudes=abs(weights).tolist(),phases_deg=np.angle(weights,deg=True).tolist(),
                  warnings=warnings,links={})
    for link in spec.get("links",[]):
        name = link["name"]
        if not name or name in result["links"]:
            raise ValueError("Choose unique receiver names")
        a,b = _angles(link)
        g = float(_db(power(a,b)*efficiency/mean))
        rx_gain = _num(link["rx_gain_dBi"],-200,100)
        fs,edge = _path(link,wavelength)
        wanted = tx+g+rx_gain-fs-edge
        noise = _num(link["noise_dBm"],-300,100)
        terms = [noise]
        interference = {}
        for src in link.get("interferers",[]):
            label = src["name"]
            if not label or label in interference:
                raise ValueError("Choose unique interference source names")
            loss,diff = _path(src,wavelength)
            value = (_num(src["eirp_dBm"],-200,150)+_num(src["rx_gain_dBi"],-200,100)
                     -loss-diff-_num(src.get("rejection_dB",0),0,300))
            interference[label] = value
            terms.append(value)
        total = float(_db(np.sum(10**(np.array(terms)/10))))
        sinr = wanted-total
        margin = sinr-_num(link["required_sinr_dB"],-200,200)
        result["links"][name] = dict(gain_dBi=g,free_space_dB=fs,diffraction_dB=edge,
            received_dBm=wanted,interference_dBm=interference,noise_plus_interference_dBm=total,
            sinr_dB=sinr,margin_dB=margin,passes_margin=margin>=0)
        if link["distance_m"]<far:
            warnings.append(f"{name} falls inside the far-field screening distance. Disregard its link verdict.")
            result["links"][name]["passes_margin"] = None
    if result["links"]:
        result["min_margin_dB"] = min(x["margin_dB"] for x in result["links"].values())
        warnings.append("Narrowband free-space paths, optional single knife edge and incoherent noise addition. Check far-field validity at both ends and for all interferers.")
    if out is not None:
        out = Path(out)
        with (out/"pattern.csv").open("w",newline="",encoding="utf8") as stream:
            w = csv.writer(stream)
            w.writerow(["theta_deg","phi_deg","power_dB"])
            for theta,row in zip(ts,gain):
                w.writerows((theta,phi,value) for phi,value in zip(ps,row))
        angles = np.arange(-180,181,step)
        azimuth = np.r_[ps,360]
        report.render(out/"report.html","Finite array and link screening",result,[
            dict(name="Signed elevation cuts through +z",x=angles,xunit="deg",yunit="dBi",
                 lines={label:_db(power(abs(angles),phi+180*(angles<0))*efficiency/mean)
                        for label,phi in [("xz",0),("yz",90),("Steering plane",p)]}),
            dict(name="Azimuth at target polar angle",x=azimuth,xunit="deg",yunit="dBi",
                 lines={"Gain":_db(power(t,azimuth)*efficiency/mean)})])
    return result
