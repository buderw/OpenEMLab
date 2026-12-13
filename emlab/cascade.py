"""Connect four-port near+/near-/far+/far- sections, including internal reflections."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
import skrf as rf

from . import network, pair


_GRID_KEYS = {"frequency_hz", "start_hz", "stop_hz", "points"}
_SOURCES = {"pair", "pair_file", "file", "delay_ps"}


def _path(spec, key):
    value = spec[key]
    if not isinstance(value, str) or not value:
        raise ValueError(f"{key} must be a nonempty path")
    return Path(value)


def _touchstone(segment, f, z0, detail, warnings):
    path = _path(segment, "file")
    order = segment.get("order", [1,2,3,4])
    if (not isinstance(order, list) or not all(type(x) is int for x in order)
            or sorted(order) != [1,2,3,4]):
        raise ValueError("order must be a permutation of 1,2,3,4")
    source_f, s, _ = network.read(path, order=order, z0=z0)
    source_f = pair._frequencies({"frequency_hz": source_f.tolist()})
    if not np.isfinite(s).all():
        raise ValueError("Nonfinite Touchstone scattering parameters")
    detail.update(file=str(path), order=order, sha256=sha256(path.read_bytes()).hexdigest())
    if f is None:
        f = source_f
    if f[0] < source_f[0] or f[-1] > source_f[-1]:
        raise ValueError(f"Sweep would extrapolate beyond the frequency range of {path}")
    indices = np.searchsorted(source_f, f)
    if np.array_equal(source_f[indices], f):
        return f, s[indices]
    # Complex linear interpolation preserves sample passivity, but can add
    # attenuation between sparse samples that differ strongly in phase.
    n = rf.Network(f=source_f, f_unit="hz", s=s, z0=z0)
    s = n.interpolate(f, coords="cart", kind="linear", return_array=True)
    warnings.append(f"{path} interpolated on the complex plane. Check phase sampling for added loss.")
    detail["interpolated"] = True
    return f, s


def _pair(segment, f, z0, detail, warnings):
    if "pair_file" in segment:
        path = _path(segment, "pair_file")
        data = path.read_bytes()
        spec = json.loads(data.decode("utf-8-sig"))
        detail.update(pair_file=str(path), sha256=sha256(data).hexdigest())
    else:
        spec = segment["pair"]
    if not isinstance(spec, dict):
        raise ValueError("Expected a pair specification object")
    settings = {k:v for k,v in spec.items() if k not in _GRID_KEYS}
    settings.update(frequency_hz=f.tolist(), z0_ohm=z0, include_fields=False)
    result = pair.solve(settings)
    warnings.extend(f"Pair sections only. {message}" for message in result["warnings"])
    detail.update({k:result[k] for k in ("impedance_diff_ohm", "impedance_common_ohm",
                                         "delay_diff_s", "delay_common_s")})
    detail["length_mm"] = spec["length_mm"]
    return np.array(result["s_real"]) + 1j*np.array(result["s_imag"])


def _delay(segment, f, detail, warnings):
    delays = segment["delay_ps"]
    if (not isinstance(delays, list) or len(delays) != 2
            or not all(type(x) in (float,int) and 0 <= x <= 1e12 for x in delays)):
        raise ValueError("delay_ps must contain two nonnegative delays in ps")
    detail["delay_ps"] = delays
    seconds = np.asarray(delays) * 1e-12
    if len(f)>1 and np.diff(f).max()*seconds.max() >= 0.4:
        warnings.append("Delay risks phase aliasing. Increase sweep resolution.")
    s = np.zeros((len(f),4,4), complex)
    for i in (0,1):
        s[:,i,i+2] = s[:,i+2,i] = np.exp(-2j*np.pi*f*seconds[i])
    return s


def solve(spec: dict) -> dict:
    """Cascade sections left to right, resolving filenames from the working directory."""
    segments = spec.get("segments") if isinstance(spec, dict) else None
    if not isinstance(segments, list) or not segments:
        raise ValueError("Expected a nonempty segments list")
    z0 = pair._number(spec, "z0_ohm", 50, minimum=1e-6, maximum=1e6)
    for index, section in enumerate(segments, 1):
        if not isinstance(section, dict) or len(section.keys() & _SOURCES) != 1:
            raise ValueError(f"Segment {index} needs one of pair, pair_file, file, delay_ps")
        unknown = section.keys() - _SOURCES - {"name", "order"}
        if unknown or ("order" in section and "file" not in section):
            raise ValueError(f"Segment {index} has unsupported settings")
    warnings = ["Ideal plane connections. Include discontinuities as explicit measured or simulated sections."]
    f = None
    # Adopt the first measured grid in the absence of an explicit request.
    if spec.keys() & _GRID_KEYS:
        f = pair._frequencies(spec)
    first = next((s for s in segments if "file" in s), None)
    first_detail = {}
    if first is not None:
        f, first_s = _touchstone(first, f, z0, first_detail, warnings)
    elif f is None:
        f = pair._frequencies({})

    details = []
    chain = None
    for index, section in enumerate(segments, 1):
        detail = {"index":index, "name":section.get("name",f"Section {index}")}
        if section is first:
            s = first_s
            detail.update(first_detail)
        elif "file" in section:
            _, s = _touchstone(section, f, z0, detail, warnings)
        elif "delay_ps" in section:
            s = _delay(section, f, detail, warnings)
        else:
            s = _pair(section, f, z0, detail, warnings)
        section_net = rf.Network(f=f, f_unit="hz", s=s, z0=z0)
        try:
            chain = section_net if chain is None else rf.network.cascade(chain, section_net)
        except np.linalg.LinAlgError as exc:
            raise ValueError(f"Singular internal connection at segment {index}") from exc
        if not np.isfinite(chain.s).all():
            raise ValueError(f"Nonfinite cascade at segment {index}")
        details.append(detail)
    return {
        "frequency_hz": f.tolist(),
        "s_real": chain.s.real.tolist(),
        "s_imag": chain.s.imag.tolist(),
        "z0_ohm": z0,
        "port_order": ["near+", "near-", "far+", "far-"],
        "segments": details,
        "warnings": list(dict.fromkeys(warnings)),
    }
