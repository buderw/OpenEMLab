"""Simply supported, isotropic board response to normal support motion."""
from pathlib import Path

import numpy as np
from scipy.linalg import eigh

from . import report
from .dc import _positive

G = 9.80665


def _pair(values, name):
    if len(values) != 2:
        raise ValueError(f"Expected two {name} values")
    return np.array([_positive(v, name) for v in values])


def _modal(spec):
    span = _pair(spec["size_mm"], "span") * .001
    h = _positive(spec["thickness_mm"], "thickness") * .001
    rho = _positive(spec["rho_kg_m3"], "density")
    E = _positive(spec["E_GPa"], "modulus") * 1e9
    nu = float(spec["poisson"])
    orders = spec["orders"]
    if not -1 < nu < .5 or len(orders) != 2 or any(type(n) != int or not 1 <= n <= 10 for n in orders):
        raise ValueError("Check Poisson ratio and use 1..10 harmonics per axis")
    indices = np.array(list(np.ndindex(*orders))) + 1
    k = np.pi * indices / span
    area = span.prod()
    mass = np.eye(len(k)) * (rho*h*area/4)
    force = rho*h*area*np.prod(2*(indices % 2)/(np.pi*indices), axis=1)
    D = E*h**3/(12*(1-nu**2))
    stiffness = np.diag(D*area/4*np.sum(k*k, axis=1)**2)
    probes = {"Center": span/2}
    pickups = {}
    parts = []
    packages = spec.get("packages", {})
    if len(spec.get("components", [])) > 24:
        raise ValueError("Use at most 24 components")
    for part in spec.get("components", []):
        ref = part["name"]
        if (not isinstance(ref, str) or not ref or ref in probes or ref in ("Base", "Board center")
                or part["package"] not in packages):
            raise ValueError("Expected unique component names and known packages")
        package = packages[part["package"]]
        width = _pair(package["size_mm"], "footprint")*.001
        pos = _pair(part["xy_mm"], "position")*.001
        if np.any(pos-width/2 < -1e-12) or np.any(pos+width/2 > span+1e-12):
            raise ValueError("Component footprint outside board")
        m = _positive(package["mass_g"], "mass")*.001
        # Average normal translation over the package rectangle.
        phi = np.prod(np.sin(k*pos)*np.sinc(k*width/(2*np.pi)), axis=1)
        mass += m*np.outer(phi, phi)
        force += m*phi
        probes[ref] = pos
        pickups[ref] = phi
        corners = []
        for i, signs in enumerate(((-1,-1), (-1,1), (1,1), (1,-1))):
            label = f"{ref} corner {i+1}"
            if label in probes:
                raise ValueError("Component name collides with a probe")
            probes[label] = pos + np.asarray(signs)*width/2
            corners.append(label)
        parts.append((ref, m, corners, package))
    for ref, xy in spec.get("probes_mm", {}).items():
        p = np.asarray(xy, float)*.001
        if (len(probes) > 150 or ref in probes or p.shape != (2,) or
                not np.isfinite(p).all() or np.any(p<0) or np.any(p>span)):
            raise ValueError("Invalid or duplicate board stress probe")
        probes[ref] = p

    eig, modes = eigh(stiffness, mass)
    omega = np.sqrt(eig)
    gamma = modes.T @ force
    # Top surface stress components in MPa per metre of sine amplitude.
    phases = np.array(list(probes.values()))[:,None,:]*k
    shape = np.prod(np.sin(phases), axis=2)
    kx, ky = k.T
    scale = E*h/2/(1-nu**2)*1e-6
    sx = scale * shape * (kx**2+nu*ky**2)
    sy = scale * shape * (ky**2+nu*kx**2)
    shear = -scale*(1-nu)*np.prod(np.cos(phases), axis=2)*kx*ky
    stress = np.stack([sx, sy, shear]) @ modes
    receivers = {"Board center":shape[0], **pickups}
    return (omega, gamma, list(probes), shape@modes, stress, list(receivers),
            np.array(list(receivers.values()))@modes, parts, h)


def _pulse(omega, gamma, damping, cfg):
    """Convolve a half sine with each modal impulse response, then ring down."""
    width = _positive(cfg["duration_ms"], "duration")*.001
    if ("height_m" in cfg) == ("peak_g" in cfg):
        raise ValueError("Choose drop height or prescribed shock amplitude")
    if "height_m" in cfg:
        rebound = float(cfg.get("restitution", 0))
        if not 0 <= rebound <= 1:
            raise ValueError("Restitution must lie in [0,1]")
        impulse = (1+rebound)*np.sqrt(2*G*_positive(cfg["height_m"],"drop height"))
        peak = impulse*np.pi/(2*width)
    else:
        if "restitution" in cfg:
            raise ValueError("Restitution applies to drops only")
        peak = _positive(cfg["peak_g"], "pulse")*G
    cycles = _positive(cfg.get("ringdown_cycles", 4), "ringdown cycles")
    end = width + cycles*2*np.pi/omega[0]
    dt = min(width/100, 2*np.pi/(40*omega[-1]))
    steps = int(np.ceil(end/dt))
    if steps>18000:
        raise ValueError("Reduce orders, pulse width or ringdown to stay within 18000 steps")
    t = np.unique(np.r_[np.linspace(0,end,steps+1),width/2,width])
    u = np.minimum(width,t)
    beta = np.pi/width
    base = peak*np.sin(beta*u)
    base[t>=width] = 0
    w = omega[:,None]
    pole = w*(-damping+1j*np.sqrt(1-damping**2))
    def kernel(rate):
        return (np.exp(pole*(t-u)+rate*u)-np.exp(pole*t))/(rate-pole)
    integral = -peak*gamma[:,None]*(kernel(1j*beta)-kernel(-1j*beta))/(2j)
    q = integral.imag/pole.imag
    speed = (pole*integral).imag/pole.imag
    acc = -gamma[:,None]*base - 2*damping*w*speed - w*w*q
    return t,base,q,acc


def _equivalent(stress):
    # Plane stress von Mises norm. For complex phasors maximize over phase exactly.
    x,y,t = stress
    norm2 = abs(x)**2 + abs(y)**2 - (x*y.conj()).real + 3*abs(t)**2
    if np.iscomplexobj(stress):
        norm2 = (norm2+abs(x*x+y*y-x*y+3*t*t))/2
    return np.sqrt(np.maximum(0,norm2))


def solve(spec, out=None):
    damping = _positive(spec["damping_ratio"], "damping")
    if damping >= 1 or not any(key in spec for key in ("sweep","shock")):
        raise ValueError("Use underdamped modes and specify a sweep or shock")
    omega,gamma,probes,shape,stress,names,receiver,parts,h = _modal(spec)
    warnings = ["Linear simply supported isotropic plate. Component loads use footprint-average motion. "
                "Stresses are sampled board surface values. No package stiffness or solder stress."]
    rows = {}
    charts = []
    violations = []
    def record(kind,x,unit,base,q,acc):
        motion = (shape@q)*1e3
        equiv = _equivalent(stress@q)
        absolute = (base+receiver@acc)/G
        peak = int(equiv.max(axis=0).argmax())
        worst = int(equiv[:,peak].argmax())
        entry = dict(peak_MPa=float(equiv.max()),worst_probe=probes[worst],
                     peak_at=float(x[peak]),axis_unit=unit,base_peak_g=float(abs(base).max()/G),
                     peak_relative_mm=float(abs(motion).max()),components={},
                     stress_MPa={ref:float(v.max()) for ref,v in zip(probes,equiv)})
        if entry["peak_relative_mm"]>h*500:
            warnings.append(f"{kind} displacement exceeds half the thickness. Check geometric nonlinearity.")
        if "stress_limit_MPa" in spec and entry["peak_MPa"]>_positive(spec["stress_limit_MPa"],"stress limit"):
            violations.append(dict(case=kind,name=probes[worst],quantity="board stress"))
        for ref,m,corners,package in parts:
            g = float(abs(absolute[names.index(ref)]).max())
            local = max(entry["stress_MPa"][p] for p in [ref,*corners])
            entry["components"][ref] = dict(peak_g=g,inertial_load_N=g*m*G,peak_board_MPa=local)
            if "limit_g" in package and g>_positive(package["limit_g"],"acceleration limit"):
                violations.append(dict(case=kind,name=ref,quantity="acceleration"))
        rows[kind] = entry
        for title,yunit,lines in [
            ("Absolute acceleration","g",dict(Base=base/G,**dict(zip(names,absolute)))),
            ("Relative displacement","mm",{"Center":motion[0]}),
            ("Surface stress","MPa",{"Envelope":equiv.max(axis=0),"Center":equiv[0]})]:
            charts.append(dict(name=kind+" / "+title,x=x,xunit=unit,yunit=yunit,
                               lines={k:(abs(v) if np.iscomplexobj(q) else v) for k,v in lines.items()}))
    if "sweep" in spec:
        cfg = spec["sweep"]
        a,b = _pair(cfg["band_Hz"],"frequency")
        n = cfg["points"]
        if b<=a or type(n)!=int or not 2<=n<=5000:
            raise ValueError("Use increasing frequency limits and 2..5000 points")
        f0 = omega/(2*np.pi)
        f = np.unique(np.r_[np.geomspace(a,b,n), f0[(f0>=a)&(f0<=b)]])
        w = 2*np.pi*f
        base = np.full_like(w,G*_positive(cfg["peak_g"],"sweep acceleration"))
        wn = omega[:,None]
        q = -gamma[:,None]*base/(wn**2-w**2+2j*damping*wn*w)
        record("Sweep",f,"Hz",base,q,-w*w*q)
    if "shock" in spec:
        t,base,q,acc = _pulse(omega,gamma,damping,spec["shock"])
        record("Shock",1000*t,"ms",base,q,acc)
        rows["Shock"]["velocity_change_m_s"] = float(base.max()*2*spec["shock"]["duration_ms"]*.001/np.pi)
    result = dict(headline=f"{omega[0]/(2*np.pi):.1f} Hz first bending mode",
                  first_mode_Hz=float(omega[0]/(2*np.pi)),mode_Hz=(omega/(2*np.pi)).tolist(),
                  peak_board_MPa=max(r["peak_MPa"] for r in rows.values()),cases=rows,
                  violations=violations,violation_count=len(violations),warnings=warnings,assumptions=spec)
    if out:
        report.render(Path(out)/"report.html","Board vibration and drop response",result,charts)
    return result
