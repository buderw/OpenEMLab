"""Ply-resolved dielectric and conductor loss models for PCB field solvers."""

from dataclasses import dataclass
import math

import numpy as np


def _number(spec, key, default=None, *, minimum=0.0, maximum=math.inf):
    x = spec.get(key, default)
    if (isinstance(x, bool) or not isinstance(x, (float, int))
            or not math.isfinite(x) or not minimum <= x <= maximum):
        raise ValueError(f"{key} must be a finite number in [{minimum}, {maximum}]")
    return float(x)


# Synthetic records are for regression use. Projects can supply measured records.
LIBRARY={
    "demo_core":{"dielectric_model":"debye","epsilon_infinity":3.65,
                 "poles":[{"delta_er":.32,"relaxation_hz":8e9},{"delta_er":.12,"relaxation_hz":1e7}]},
    "demo_resin":{"dielectric_model":"tabulated",
                  "table":[[0,3.55,0],[1e9,3.45,.009],[5e9,3.41,.012],[20e9,3.38,.016]]},
}


def _dispersion(settings,f):
    if settings["dielectric_model"]=="tabulated":
        table=np.asarray(settings["table"],float)
        if table.ndim!=2 or table.shape[0]<2 or table.shape[1]!=3 or not np.isfinite(table).all():
            raise ValueError("Use finite [Hz, er, loss tangent] rows.")
        hz,dk,df=table.T
        if hz[0]<0 or np.any(np.diff(hz)<=0) or np.any(dk<1) or np.any(df<0) or np.any(df>1):
            raise ValueError("Expected increasing frequencies, Dk >= 1 and loss tangent in [0,1].")
        if f.min()<hz[0] or f.max()>hz[-1]:
            raise ValueError("Material table must cover the sweep and reference frequency.")
        return np.interp(f,hz,dk)*(1-1j*np.interp(f,hz,df))
    eps=np.full(f.shape,_number(settings,"epsilon_infinity",minimum=1),complex)
    poles=settings["poles"]
    if not isinstance(poles,list) or not 1<=len(poles)<=64:
        raise ValueError("Provide one to 64 Debye poles.")
    for pole in poles:
        _keys(pole,{"delta_er","relaxation_hz"},"Debye pole")
        eps+=_number(pole,"delta_er")/(1+1j*f/_number(pole,"relaxation_hz",minimum=1e-12))
    return eps


def _relative_eps(spec, er, tan_delta, f):
    """Complex dielectric constant relative to its real part at the reference."""
    model = spec.get("dielectric_model", "constant")
    if model in ("debye","tabulated"):
        return _dispersion(spec,np.asarray(f))/er
    if model == "constant":
        if any(k in spec for k in ("reference_hz", "relaxation_low_hz", "relaxation_high_hz")):
            raise ValueError("Dielectric reference and relaxation limits require dielectric_model=wideband")
        return np.full(f.shape, 1 - 1j*tan_delta)
    if model != "wideband":
        raise ValueError("dielectric_model must be constant or wideband")
    low = _number(spec, "relaxation_low_hz", 1e3, minimum=1e-6, maximum=1e18)
    high = _number(spec, "relaxation_high_hz", 1e12, minimum=1e-6, maximum=1e18)
    ref = _number(spec, "reference_hz", 1e9, minimum=1e-6, maximum=1e18)
    if not low < ref < high:
        raise ValueError("Require relaxation_low_hz < reference_hz < relaxation_high_hz")
    # A continuum of Debye relaxations uniform in log frequency. At the
    # reference frequency the normalized response is exactly 1 - j*tan_delta.
    reference = np.log((high + 1j*ref)/(low + 1j*ref))
    if reference.imag >= 0:
        raise ValueError("Relaxation limits must be sufficiently separated")
    slope = -tan_delta/reference.imag
    high_limit = 1 - slope * reference.real
    if er*high_limit < 1:
        raise ValueError("Wideband fit gives high-frequency relative permittivity below 1")
    return high_limit + slope*np.log((high + 1j*f)/(low + 1j*f))


_FREQ = {"reference_hz", "relaxation_low_hz", "relaxation_high_hz"}
_DISP={"epsilon_infinity","poles","table"}
_PARAMS = {"er", "tan_delta", "dielectric_model"} | _FREQ | _DISP
_MU = 4e-7*np.pi


def _keys(obj, allowed, path):
    if not isinstance(obj, dict):
        raise ValueError(f"{path} must be an object")
    extra = set(obj) - allowed
    if extra:
        raise ValueError(f"Unsupported {path} keys: {sorted(extra)}")


def _dielectric(spec, props, key):
    settings = {k: spec[k] for k in _PARAMS if k in spec}
    if "material" in props:
        keyname=props["material"]
        library=spec.get("material_library",{})
        if not isinstance(library,dict) or not isinstance(keyname,str) or keyname not in (LIBRARY|library):
            raise ValueError("Unknown material library entry.")
        record=(LIBRARY|library)[keyname]
        _keys(record,_PARAMS,"material record")
        if set(props) & _PARAMS:
            raise ValueError("Use a material name or explicit properties.")
        settings={"name":keyname,**record}
    if props.get("dielectric_model") and props["dielectric_model"]!=settings.get("dielectric_model"):
        for k in _DISP:
            settings.pop(k,None)
        if props["dielectric_model"] in ("debye","tabulated"):
            for k in ("er","tan_delta","relaxation_low_hz","relaxation_high_hz"):
                settings.pop(k,None)
    if props.get("dielectric_model") == "constant":
        for k in _FREQ:
            settings.pop(k, None)
    settings.update(props)
    name = settings.get("name", key)
    if not isinstance(name, str) or not name.strip():
        raise ValueError(f"{key}.name must be a nonempty string")
    model = settings.get("dielectric_model", "constant")
    if model in ("debye","tabulated"):
        fields={"table"} if model=="tabulated" else {"epsilon_infinity","poles"}
        if not fields<=settings.keys() or settings.keys() & ((_DISP-fields)|{"er","tan_delta","relaxation_low_hz","relaxation_high_hz"}):
            raise ValueError("Provide only the required dispersion parameters.")
        ref=_number(settings,"reference_hz",1e9,minimum=1e-12)
        eps=_dispersion(settings,np.array([ref]))[0]
        return dict(id=key,name=name,er=float(eps.real),tan_delta=float(-eps.imag/eps.real),
                    dielectric_model=model,reference_hz=ref,**{k:settings[k] for k in fields})
    if settings.keys() & _DISP:
        raise ValueError("Unexpected dispersion parameters.")
    result = dict(id=key, name=name, er=_number(settings,"er",minimum=1,maximum=1000),
                  tan_delta=_number(settings,"tan_delta",0,maximum=1), dielectric_model=model)
    if model == "wideband":
        result.update(reference_hz=settings.get("reference_hz",1e9),
                      relaxation_low_hz=settings.get("relaxation_low_hz",1e3),
                      relaxation_high_hz=settings.get("relaxation_high_hz",1e12))
    elif model != "constant" or _FREQ.intersection(settings):
        raise ValueError(f"{key} needs constant or wideband. Only wideband takes frequency settings.")
    return result


def _plies(spec, side, default_height=None):
    height_key = "height_mm" if side == "below" else "top_height_mm"
    layers_key = f"{side}_layers"
    if layers_key not in spec:
        height = _number(spec, height_key, default_height, minimum=1e-6, maximum=1e6)
        entries = [{"thickness_mm":height}]
    else:
        entries = spec[layers_key]
    if not isinstance(entries,list) or not 1 <= len(entries) <= 32:
        raise ValueError(f"{layers_key} needs from 1 to 32 plies, ordered from trace outward")
    plies = []
    for i, entry in enumerate(entries):
        key = f"{side}_{i+1}"
        _keys(entry, _PARAMS | {"name", "thickness_mm","material"}, key)
        layer = _dielectric(spec, entry, key)
        layer["thickness_mm"] = _number(entry,"thickness_mm",minimum=1e-6, maximum=1e6)
        plies.append(layer)
    height = math.fsum(layer["thickness_mm"] for layer in plies)
    if height_key in spec and not math.isclose(
            height, _number(spec,height_key,minimum=1e-6,maximum=1e6), abs_tol=1e-9):
        raise ValueError(f"{height_key} disagrees with sum of {layers_key} thicknesses")
    return plies, height


@dataclass
class Stack:
    layers: list
    er: np.ndarray
    h: float
    top: float
    relative_eps: list

    def effective_response(self, participation):
        # Accumulate using one temporary frequency array per ply.
        return sum(participation[layer["id"]] * eps
                   for layer,eps in zip(self.layers, self.relative_eps))


def stack(spec, t, f, padding):
    """Construct a stack in ascending y. Inputs are ordered from trace outward."""
    f = np.asarray(f, dtype=float)
    if f.ndim != 1 or not len(f) or not np.isfinite(f).all() or np.any(f<0):
        raise ValueError("Expected finite nonnegative frequencies in Hz")
    if spec.get("kind","microstrip") not in ("microstrip","stripline"):
        raise ValueError("Expected microstrip or stripline")
    embedded = spec.get("kind") == "stripline"
    if not embedded and "top_height_mm" in spec:
        raise ValueError("Use above_layers to set a microstrip coating thickness")
    below, h = _plies(spec, "below")
    above, upper = _plies(spec, "above", h) if embedded or "above_layers" in spec else ([],0)
    air = dict(name="Air", er=1., tan_delta=0., dielectric_model="constant", open_air=True)
    layers = list(reversed(below))
    if t:
        if "gap_material" in spec:
            props = spec["gap_material"]
            _keys(props, _PARAMS | {"name","material"}, "gap_material")
            fill = _dielectric(spec, props, "gap")
        else:
            fill = below[0] if embedded else above[0] if above else air
        layers.append(dict(fill, id="gap", thickness_mm=t*1e3))
    elif "gap_material" in spec:
        raise ValueError("gap_material requires positive copper thickness")
    layers.extend(above)
    if not embedded:
        layers.append(dict(air, id="air", thickness_mm=h*padding))
    if len(layers)*len(f) > 3_000_000:
        raise ValueError("Reduce the frequency point count or dielectric layer count")
    spectra = [_relative_eps(layer,layer["er"],layer["tan_delta"],f) for layer in layers]
    return Stack(layers, np.array([layer["er"] for layer in layers]),
                 h*1e-3, upper*1e-3 if embedded else 0, spectra)


def _causal_atan(x):
    """Reactive companion to Rs*atan(x), normalized by Rs, for x proportional to f.

    For exp(+jwt), the subtracted impedance dispersion relation gives
    (2/pi) PV integral sqrt(t)*atan(x*t)/(t**2-1) dt over positive t.
    Differentiating in x and splitting into partial fractions gives
    (sqrt(2/x)-1)/(1+x**2). Integrate from zero using u=sqrt(x).
    atan2 keeps the continuous branch across x=1.
    """
    v = np.sqrt(2*x)
    return .5*np.log1p(2*v/(1+x-v)) + np.arctan2(v, 1-x) - np.arctan(x)


def roughness(settings, f, rho):
    """Excess surface impedance divided by smooth sheet resistance, for exp(+jwt)."""
    if not isinstance(settings, dict):
        raise ValueError("Roughness requires a model object")
    model = settings.get("model")
    if model == "smooth":
        _keys(settings, {"model"}, "smooth")
        return np.zeros_like(f, dtype=complex)
    if not rho:
        raise ValueError("Roughness requires positive conductor resistivity")
    if rho < 1e-30:
        raise ValueError("Unphysical resistivity for roughness model. Use zero for perfect conductors.")
    # Inverse skin depth in inverse micrometres. This is finite at DC.
    inverse_delta = 1e-6*np.sqrt(np.pi*_MU*f/rho)
    if model in ("gradient","groiss"):
        _keys(settings, {"model","rms_um"} | ({"layers"} if model=="gradient" else set()), model)
        rms = _number(settings, "rms_um", maximum=1e3)
        # Normalize by smooth sheet resistance. q is height / skin depth,
        # so both corrections have a well-defined DC limit.
        q = rms*inverse_delta
        if model=="groiss":
            ratio=np.divide(.5,q,out=np.full_like(q,np.inf),where=q>0)
            return (1+1j)*np.exp(-ratio**1.6)
        from scipy.special import ndtr
        layers=settings.get("layers",128)
        if type(layers)!=int or not 4<=layers<=2048:
            raise ValueError("Use 4 to 2048 gradient slices")
        z=np.full_like(q,1+1j,dtype=complex)
        # Transform the bulk termination toward air through a Gaussian
        # conductivity profile. Shift the magnetic reference to mean height.
        for root in np.sqrt(ndtr(4-(np.arange(layers)+.5)*8/layers)):
            local=(1+1j)/root
            t=np.tanh((1+1j)*root*8*q/layers)
            z=local*(z+local*t)/(local+z*t)
        return np.where(q==0,0j,z-8j*q-(1+1j))
    if model == "hammerstad":
        _keys(settings, {"model", "rms_um"}, "hammerstad")
        rms = _number(settings, "rms_um", maximum=1e3)
        return (2/np.pi)*np.arctan(1.4*(rms*inverse_delta)**2)
    if model in ("modified_hammerstad", "causal_hammerstad"):
        _keys(settings, {"model", "rms_um", "roughness_factor"}, model)
        rms = _number(settings, "rms_um", maximum=1e3)
        rf = _number(settings, "roughness_factor", minimum=1, maximum=1e4)
        x = 1.4*(rms*inverse_delta)**2
        loss = np.arctan(x)
        reactive = _causal_atan(x) if model == "causal_hammerstad" else loss
        return (rf-1)*(2/np.pi)*(loss+1j*reactive)
    if model == "multi_huray":
        _keys(settings, {"model", "populations"}, model)
        populations = settings.get("populations")
        if not isinstance(populations, list) or not 1 <= len(populations) <= 32:
            raise ValueError("Provide 1 to 32 Huray populations")
        excess = np.zeros_like(f, dtype=complex)
        for population in populations:
            _keys(population, {"radius_um", "surface_ratio"}, "Huray population")
            excess += roughness(dict(population, model="huray"), f, rho)
        return excess
    if model == "huray":
        _keys(settings, {"model", "radius_um", "surface_ratio"}, "huray")
        radius = _number(settings, "radius_um", minimum=1e-6, maximum=1e3)
        ratio = _number(settings, "surface_ratio", maximum=1e4)
        # The real part is the classic single-population Huray excess loss.
        # The imaginary part gives the causal continuation of that correction.
        u = radius * inverse_delta
        return (1.5*ratio)*u*(u + 1j*(u+1))/(u*u+u+0.5)
    raise ValueError("Unknown roughness model. Choose smooth, gradient, groiss, hammerstad, modified_hammerstad, causal_hammerstad, huray or multi_huray")


def surface_impedance(settings, f, rho):
    """Complex thick-conductor surface impedance in ohms per square."""
    f = np.asarray(f, dtype=float)
    if not np.isfinite(f).all() or np.any(f < 0):
        raise ValueError("Surface impedance requires nonnegative finite frequencies in Hz")
    rho = _number({"rho_ohm_m":rho},"rho_ohm_m", maximum=1)
    rs = np.sqrt(np.pi*_MU*f*rho)
    return rs*(1+1j+roughness(settings,f,rho))

def export_stack(path,details,spec):
    """Report the computational plies separately from copper geometry."""
    import csv
    layers=details["layers_bottom_to_top"]
    with path.open("w",newline="",encoding="utf8") as stream:
        writer=csv.writer(stream)
        writer.writerow(["region","name","thickness_mm","model","reference_hz","Dk","Df"])
        for layer in layers:
            name=layer["name"]
            if name.lstrip().startswith(("=","+","-","@")):
                name="'"+name
            writer.writerow([layer["id"],name,layer["thickness_mm"],layer["dielectric_model"],
                             layer.get("reference_hz",""),layer["er"],layer["tan_delta"]])
    checks=spec.get("fabrication_limits",{})
    _keys(checks,{"min_width_mm","min_gap_mm","min_ply_mm","max_trace_aspect"},"fabrication_limits")
    issues=[]
    for k in checks:
        limit=_number(checks,k,minimum=1e-12)
        if k=="min_ply_mm":
            for ply in layers:
                if ply["id"] not in ("air","gap") and ply["thickness_mm"]<limit:
                    issues.append(ply["id"]+" below minimum ply thickness")
        elif k=="max_trace_aspect":
            if spec.get("thickness_mm",0)/spec["width_mm"]>limit:
                issues.append("Trace thickness / width exceeds limit")
        elif spec[k[4:]]<limit:
            issues.append(k[4:]+" below fabrication limit")
    return issues
