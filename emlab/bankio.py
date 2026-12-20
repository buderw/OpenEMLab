"""Single-ended multi-lane networks, ordered near P/N pairs then far P/N pairs."""
from pathlib import Path
import re

import numpy as np

from . import touchstone


_PORT = re.compile(r"port\s*\[\s*(\d+)\s*\]\s*=\s*(.*)", re.I)
_IMPEDANCE = re.compile(r"port\s+impedance\b\s*[:=]?\s*(.*)", re.I)
_EXPONENT = re.compile(r"(?<=\d)[dD](?=[+-]?\d)")
_EXPORT = ("HFSS port impedance comments conflict with fixed real references or are incomplete. "
           "Re-export single-ended S with a shared real reference and disable Gamma and Impedance Comments.")


def _lines(stream, names, info):
    """Check optional HFSS impedance comments against the reference used for S."""
    pending = None

    def check():
        refs = np.asarray(info.get("original_reference_ohm", []))
        n = len(refs)
        if not n or len(pending) not in (2*n, 2*n*n):
            raise ValueError(_EXPORT)
        expected = refs if len(pending) == 2*n else np.diag(refs).ravel()
        if np.any(np.asarray(pending[1::2]) != 0) or not np.array_equal(pending[::2], expected):
            raise ValueError(_EXPORT)
        info["verified_impedance_comments"] = True

    for raw in stream:
        line, sep, comment = raw.partition("!")
        if pending is not None or sep:
            comment = comment.strip()
            if pending is not None:
                if not line.strip() and comment and comment[0] in "+-.0123456789":
                    pending.extend(map(float, _EXPONENT.sub("e", comment).split()))
                    continue
                check()
                pending = None
            if match := _PORT.fullmatch(comment):
                names[int(match[1])] = match[2].strip()
            elif match := _IMPEDANCE.fullmatch(comment):
                pending = list(map(float, _EXPONENT.sub("e", match[1]).split()))
        if line.strip():
            line = line.strip().lower()
            yield _EXPONENT.sub("e", line) if "d" in line else line
    if pending is not None:
        check()


def _reference(z0):
    if (isinstance(z0, bool) or not isinstance(z0, (float, int, np.floating, np.integer))
            or not np.isfinite(z0) or z0 <= 0):
        raise ValueError("Expected a finite positive real reference.")
    return float(z0)


def _frequencies(f):
    if np.iscomplexobj(f):
        raise ValueError("Expected real frequencies.")
    f = np.asarray(f, float)
    if f.ndim != 1 or not len(f) or f[0] < 0 or not np.isfinite(f).all() or np.any(np.diff(f) <= 0):
        raise ValueError("Expected increasing nonnegative frequencies.")
    return f


def read(source, f, z0, *, bus=False):
    """Read selected ports together, terminating unused ports at their native references."""
    z0 = _reference(z0)
    if not isinstance(source, dict) or not isinstance(source.get("file"), (str, Path)):
        raise ValueError("Specify a Touchstone file and explicit port order.")
    path = Path(source["file"])
    if not touchstone.is_multiport(path):
        raise ValueError("Use .sNp or .ts for a single-ended network.")
    order = source.get("order")
    if (not isinstance(order, (tuple, list)) or not order or len(order) % (2 if bus else 4)
            or any(type(i) is not int or i < 1 for i in order) or len(set(order)) != len(order)):
        raise ValueError("Specify explicit order of 4*N distinct positive port numbers, near P/N then far P/N.")
    names, info = {}, dict(file=str(path), order=list(order), notices=[], interpolated=False)
    with path.open(encoding="utf-8-sig") as stream:
        lines = _lines(stream, names, info)
        scale, form, count, header = touchstone._header(lines, path.suffix.lower())
        info.update(header)
        if max(order) > info["nports"]:
            raise ValueError("Requested port exceeds the port count.")
        native, s = touchstone._sweep(lines, scale, form, count, info)
    info["port_names"] = [names.get(i) for i in order]
    info["matched_ports"] = sorted(set(range(1, info["nports"]+1)).difference(order))
    info["native_range_hz"] = [float(native[0]), float(native[-1])]
    info["native_points"] = len(native)
    if info["matched_ports"]:
        info["notices"].append("Unused ports are matched at their original reference impedances.")
    refs = np.asarray(info["original_reference_ohm"])[np.asarray(order)-1]
    info["renormalized"] = bool(np.any(refs != z0))
    if info["renormalized"]:
        s = touchstone._renormalize(s, refs, z0)
        info["notices"].append(f"Selected ports renormalized to {z0:g} ohms.")
    if f is None:
        return native, s, info
    f = _frequencies(f)
    if f[0] < native[0] or f[-1] > native[-1]:
        raise ValueError(f"{path} spans {native[0]:g} to {native[-1]:g} Hz. Cannot extrapolate.")
    if np.array_equal(f, native):
        return native, s, info
    upper = np.searchsorted(native, f)
    between = native[upper] != f
    result = s[upper]
    if np.any(between):
        hi = upper[between]
        lo = hi - 1
        w = ((f[between] - native[lo]) / (native[hi] - native[lo]))[:, None, None]
        result[between] = (1-w)*s[lo] + w*s[hi]
        info["interpolated"] = True
        info["notices"].append("Linear complex S interpolation can attenuate undersampled delay responses.")
    return f, result, info


def _network(s, bus=False):
    s = np.asarray(s, complex)
    if (s.ndim != 3 or not len(s) or not s.shape[1] or s.shape[1] % (2 if bus else 4)
            or s.shape[1] != s.shape[2] or not np.isfinite(s).all()):
        raise ValueError("Expected finite square scattering matrices with 4*N ports.")
    return s


def cascade(left, right, *, bus=False):
    """Join all far ports to all near ports at common frequencies and reference."""
    a, b = _network(left,bus), _network(right,bus)
    if a.shape != b.shape:
        raise ValueError("Cascade networks must have the same shape.")
    m = a.shape[1] // 2
    a22, b11 = a[:, m:, m:], b[:, :m, :m]
    # x, y are the internal waves incident on the right and left networks.
    # Eliminate y = B11 x + [0 B12] to solve for all excitations together.
    rhs = np.concatenate((a[:, m:, :m], a22 @ b[:, :m, m:]), axis=2)
    try:
        x = np.linalg.solve(np.eye(m) - a22 @ b11, rhs)
    except np.linalg.LinAlgError as exc:
        raise ValueError("Singular cascade at the connected ports.") from exc
    y = b11 @ x
    y[:, :, m:] += b[:, :m, m:]
    out = np.concatenate((a[:, :m, m:] @ y, b[:, m:, :m] @ x), axis=1)
    out[:, :m, :m] += a[:, :m, :m]
    out[:, m:, m:] += b[:, m:, m:]
    if not np.isfinite(out).all():
        raise ValueError("Nonfinite cascade result.")
    return out


def write(path, f, s, z0, *, names=None):
    """Write legacy single-ended .sNp in row order, four RI pairs per line."""
    path = Path(path)
    f, s, z0 = _frequencies(f), _network(s,names is not None), _reference(z0)
    n = s.shape[1]
    if len(f) != len(s) or n > 4096 or path.suffix.lower() != f".s{n}p":
        raise ValueError(f"Provide matching frequency records and a .s{n}p file (maximum 4096 ports).")
    if names is not None and (len(names)!=n or n<4):
        raise ValueError("Provide one name per physical port and at least four ports.")
    with path.open("w", encoding="ascii", newline="\n") as stream:
        stream.write(f"# Hz S RI R {z0:.17g}\n")
        for i in range(n):
            if names is not None:
                stream.write(f"! Port[{i+1}] = {names[i]}\n")
                continue
            side = "near" if i < n//2 else "far"
            stream.write(f"! Port[{i+1}] = {side}_{1+(i//2)%(n//4)}_{'PN'[i%2]}\n")
        for hz, matrix in zip(f, s):
            stream.write(f"{hz:.17g} ")
            for row in matrix:
                for start in range(0,n,4):
                    stream.write(" ".join(f"{z.real:.17g} {z.imag:.17g}" for z in row[start:start+4])+"\n")
