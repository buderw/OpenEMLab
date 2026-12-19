"""Surface impedances and wide, parallel-plate TEM transmission lines."""
import json
from pathlib import Path

import numpy as np

from . import circuit, report
from .materials import _number, surface_impedance

MU = 4e-7*np.pi
EPS = 1/(MU*299792458**2)


def _grid(values):
    f = np.asarray(values,float)
    if (f.ndim!=1 or not 2<=len(f)<=5001 or not np.isfinite(f).all()
            or f[0]<=0 or np.any(np.diff(f)<=0)):
        raise ValueError("Use 2 to 5001 strictly increasing positive frequencies")
    return f


def _surface(face,f):
    model = face["model"]
    if model=="linked":
        if set(face)!={"model","file","face"}:
            raise ValueError("Linked boundaries cannot override material data")
        path = Path(face["file"])
        if path.suffix.lower()!=".json" or face["face"] not in ("upper","lower"):
            raise ValueError("Choose upper or lower from an impedance JSON")
        data = json.loads(path.read_text(encoding="utf8"))
        if data["reference"]!="mean_plane_exp_jwt":
            raise ValueError("Unsupported impedance reference")
        hz = _grid(data["frequency_hz"])
        if hz[0]>f[0] or hz[-1]<f[-1]:
            raise ValueError("Linked boundary must cover the full sweep")
        s = data[face["face"]]
        r,x = (np.asarray(s[key],float) for key in ("R_ohm","X_ohm"))
        if (r.shape!=hz.shape or x.shape!=hz.shape or np.any(r<0)
                or not np.isfinite(r).all() or not np.isfinite(x).all()):
            raise ValueError("Invalid boundary data")
        return np.interp(f,hz,r+1j*x)
    if model not in ("smooth","groiss","gradient"):
        raise ValueError("Expected smooth, groiss, gradient or linked")
    allowed = {"model","conductivity_S_m"}
    if model!="smooth":
        allowed.add("rms_um")
    if model=="gradient":
        allowed.add("layers")
    if set(face)-allowed:
        raise ValueError("Unexpected surface properties")
    sigma = _number(face,"conductivity_S_m",58e6,minimum=1)
    return surface_impedance({k:v for k,v in face.items() if k!="conductivity_S_m"},f,1/sigma)


def solve(spec,out=None):
    f = _grid(spec["frequency_hz"])
    length,width,gap = [_number(spec,k,minimum=1e-9)*1e-3 for k in ("length_mm","width_mm","gap_mm")]
    ref = _number(spec,"reference_ohm",50,minimum=1e-9)
    er = _number(spec,"er",minimum=1)
    loss = _number(spec,"tan_delta",0,maximum=1)
    upper,lower = [_surface(spec[key],f) for key in ("upper","lower")]
    jw = 2j*np.pi*f
    series = (upper+lower+jw*MU*gap)/width
    shunt = jw*EPS*er*(1-1j*loss)*width/gap
    if np.any(series.imag<=0):
        raise ValueError("Surface reference correction exceeds external inductance")
    gamma = np.sqrt(series*shunt)
    zc = series/gamma
    rho = (zc-ref)/(zc+ref)
    t = np.exp(-length*gamma)
    denom = 1-(rho*t)**2
    s11 = rho*(1-t*t)/denom
    s21 = t*(1-rho*rho)/denom
    il = -20*np.log10(np.maximum(1e-15,abs(s21)))
    notes = ["Wide parallel plates, nonmagnetic thick conductors and quasi-TEM propagation. "
             "Check finite thickness, surface resolution, edges and higher modes independently."]
    models = {spec[key]["model"] for key in ("upper","lower")}
    if "linked" in models:
        notes.append("Linked surface impedance uses linear complex interpolation. Verify material and reference planes.")
    if "groiss" in models:
        notes.append("Groiss saturates at twice the smooth impedance. Frequency-domain screening only.")
    if width<10*gap or f[-1]*gap*np.sqrt(er)>3e7:
        notes.append("Check the parallel-plate and electrically small gap assumptions.")
    data = dict(reference="mean_plane_exp_jwt",frequency_hz=f.tolist())
    for name,z in (("upper",upper),("lower",lower)):
        data[name] = dict(R_ohm=z.real.tolist(),X_ohm=z.imag.tolist())
    result = dict(headline=f"{il.max():.4g} dB peak insertion loss", peak_loss_dB=float(il.max()),
                  max_reflection=float(max(abs(s11))), impedance=data, assumptions=spec, warnings=notes)
    if out:
        out = Path(out)
        out.mkdir(exist_ok=True,parents=True)
        (out/"impedance.json").write_text(json.dumps(data,indent=2,allow_nan=False),encoding="utf8")
        with (out/"channel.s2p").open("w",encoding="ascii") as stream:
            stream.write(f"# Hz S RI R {ref}\n")
            for hz,a,b in zip(f,s11,s21):
                print(hz,a.real,a.imag,b.real,b.imag,b.real,b.imag,a.real,a.imag,file=stream)
        circuit._write(out/"sweep.csv",dict(frequency_hz=f,loss_dB=il,series_ohm_m=series.real,
                                          phase_rad_m=gamma.imag,attenuation_Np_m=gamma.real))
        report.render(out/"report.html","Foil boundary and line",result,[
            dict(name="Surface resistance",x=f,xunit="Hz",yunit="ohm/sq",lines={"Upper":upper.real,"Lower":lower.real}),
            dict(name="Surface reactance at mean plane",x=f,xunit="Hz",yunit="ohm/sq",lines={"Upper":upper.imag,"Lower":lower.imag}),
            dict(name="Insertion loss",x=f,xunit="Hz",yunit="dB",lines={"Line":il})])
    return result
