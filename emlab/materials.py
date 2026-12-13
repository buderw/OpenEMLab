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


def _relative_eps(spec, er, tan_delta, f):
    """Complex dielectric constant relative to its real part at the reference."""
    model = spec.get("dielectric_model", "constant")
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
_PARAMS = {"er", "tan_delta", "dielectric_model"} | _FREQ
_MU = 4e-7*np.pi


def _keys(obj, allowed, path):
    if not isinstance(obj, dict):
        raise ValueError(f"{path} must be an object")
    extra = set(obj) - allowed
    if extra:
        raise ValueError(f"Unsupported {path} keys: {sorted(extra)}")


def _dielectric(spec, props, key):
    settings = {k: spec[k] for k in _PARAMS if k in spec}
    if props.get("dielectric_model") == "constant":
        for k in _FREQ:
            settings.pop(k, None)
    settings.update(props)
    name = settings.get("name", key)
    if not isinstance(name, str) or not name.strip():
        raise ValueError(f"{key}.name must be a nonempty string")
    model = settings.get("dielectric_model", "constant")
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
        _keys(entry, _PARAMS | {"name", "thickness_mm"}, key)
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
            _keys(props, _PARAMS | {"name"}, "gap_material")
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
    if model == "hammerstad":
        _keys(settings, {"model", "rms_um"}, "hammerstad")
        rms = _number(settings, "rms_um", maximum=1e3)
        return (2/np.pi)*np.arctan(1.4*(rms*inverse_delta)**2)
    if model == "huray":
        _keys(settings, {"model", "radius_um", "surface_ratio"}, "huray")
        radius = _number(settings, "radius_um", minimum=1e-6, maximum=1e3)
        ratio = _number(settings, "surface_ratio", maximum=1e4)
        # The real part is the classic single-population Huray excess loss.
        # The imaginary part gives the causal continuation of that correction.
        u = radius * inverse_delta
        return (1.5*ratio)*u*(u + 1j*(u+1))/(u*u+u+0.5)
    raise ValueError("Choose smooth, hammerstad or huray for conductor roughness")


def surface_impedance(settings, f, rho):
    """Complex thick-conductor surface impedance in ohms per square."""
    f = np.asarray(f, dtype=float)
    if not np.isfinite(f).all() or np.any(f < 0):
        raise ValueError("Surface impedance requires nonnegative finite frequencies in Hz")
    rho = _number({"rho_ohm_m":rho},"rho_ohm_m", maximum=1)
    rs = np.sqrt(np.pi*_MU*f*rho)
    return rs*(1+1j+roughness(settings,f,rho))
