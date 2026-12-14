"""Read single-ended Touchstone sweeps one frequency at a time."""
from pathlib import Path
import re

import numpy as np


_UNITS = {"hz":1, "khz":1e3, "mhz":1e6, "ghz":1e9}


def is_multiport(path):
    return bool(re.fullmatch(r"\.(?:ts|s(?:[4-9]|[1-9][0-9]+)p)", Path(path).suffix.lower()))


def check_order(order):
    if (not isinstance(order, (tuple, list)) or len(order) != 4 or
            any(type(i) is not int or i < 1 for i in order) or len(set(order)) != 4):
        raise ValueError("Specify four distinct positive port numbers in near+, near-, far+, far- order.")


def _lines(stream):
    for raw in stream:
        line, _, comment = raw.partition("!")
        if comment.strip().lower().startswith("port impedance"):
            raise ValueError("Vendor port impedance extensions require re-export with fixed real references.")
        line = line.strip().lower()
        if line:
            yield line


def _options(line):
    if not line.startswith("#"):
        raise ValueError("Missing Touchstone # option line.")
    tokens = iter(line[1:].split())
    settings = {}
    for token in tokens:
        if token in _UNITS:
            key = "unit"
        elif token in ("ri", "ma", "db"):
            key = "format"
        elif token == "s":
            key = "parameter"
        elif token == "r":
            key = "reference"
            token = float(next(tokens, "nan"))
            if not np.isfinite(token) or token <= 0:
                raise ValueError("Expected a positive real reference after R.")
        else:
            raise ValueError(f"Unsupported option {token}. Only single-ended S data is supported.")
        if key in settings:
            raise ValueError(f"Duplicate Touchstone option {key}.")
        settings[key] = token
    return (_UNITS[settings.get("unit", "ghz")], settings.get("format", "ma"),
            settings.get("reference", 50.))


def _header(lines, suffix):
    line = next(lines, "")
    version = "1.0"
    if line.startswith("[version]"):
        version = line[9:].strip()
        if version != "2.0":
            raise ValueError("Expected Touchstone 2.0 or legacy data without a version header.")
        line = next(lines, "")
    scale, form, reference = _options(line)
    declared = int(suffix[2:-1]) if suffix != ".ts" else None
    if version == "1.0":
        if declared is None:
            raise ValueError("Legacy input needs the port count in the .sNp extension.")
        ports = declared
    else:
        line = next(lines, "")
        if not line.startswith("[number of ports]"):
            raise ValueError("Expected [Number of Ports] after option line.")
        ports = int(line.split("]", 1)[1])
        if declared is not None and ports != declared:
            raise ValueError("Port count disagrees with filename.")
    if not 4 <= ports <= 4096:
        raise ValueError("Expected between four and 4096 ports.")
    count, matrix, refs = None, "full", [reference]*ports
    if version == "2.0":
        seen = set()
        for line in lines:
            if line == "[network data]":
                break
            key, sep, arg = line.partition("]")
            if not sep or key in seen:
                raise ValueError(f"Malformed or duplicate Touchstone keyword {key}].")
            seen.add(key)
            if key == "[number of frequencies":
                count = int(arg)
                if count <= 0:
                    raise ValueError("Expected a positive frequency count.")
            elif key == "[matrix format":
                matrix = arg.strip()
                if matrix not in ("full", "lower", "upper"):
                    raise ValueError("Unknown matrix format.")
            elif key == "[reference":
                refs = arg.split()
                while len(refs) < ports:
                    more = next(lines, "")
                    if not more or more.startswith("["):
                        break
                    refs.extend(more.split())
                refs = list(map(float, refs))
                if len(refs) != ports or not np.isfinite(refs).all() or min(refs) <= 0:
                    raise ValueError("Expected one positive real reference per port.")
            else:
                raise ValueError(f"Unsupported keyword {key}]. Supply single-ended S data only.")
        else:
            raise ValueError("Missing [Network Data].")
        if count is None:
            raise ValueError("Missing [Number of Frequencies].")
    return scale, form, count, dict(version=version, nports=ports, matrix_format=matrix,
                                   original_reference_ohm=refs)


def _indices(ports, matrix, order):
    # Touchstone traverses each row, including the diagonal. Triangular
    # data is reciprocal, so use the same entry without conjugation.
    p = np.asarray(order)-1
    i, j = p[:, None], p[None, :]
    if matrix == "full":
        return ports*ports, i*ports + j
    lo, hi = np.minimum(i, j), np.maximum(i, j)
    if matrix == "lower":
        index = hi*(hi+1)//2 + lo
    else:
        index = lo*ports - lo*(lo+1)//2 + hi
    return ports*(ports+1)//2, index


def _sweep(lines, scale, form, count, info):
    size, index = _indices(info["nports"], info["matrix_format"], info["order"])
    frequencies, selected, row = [], [], []
    for line in lines:
        if line == "[end]" and info["version"] == "2.0":
            if next(lines, None) is not None:
                raise ValueError("Unexpected content after [End].")
            break
        row.extend(line.split())
        if len(row) < 1 + 2*size:
            continue
        if len(row) > 1 + 2*size:
            raise ValueError("Extra data in frequency record.")
        values = np.asarray(row, float)
        hz = float(values[0])*scale
        if not np.isfinite(values).all() or not np.isfinite(hz):
            raise ValueError("Expected finite Touchstone values.")
        if hz < 0 or (frequencies and hz <= frequencies[-1]):
            raise ValueError("Expected increasing nonnegative frequencies.")
        if form == "ma" and np.any(values[1::2] < 0):
            raise ValueError("Expected nonnegative magnitudes.")
        frequencies.append(hz)
        selected.append(values[1:].reshape(-1, 2)[index])
        row.clear()
    else:
        if info["version"] == "2.0":
            raise ValueError("Missing [End].")
    if row or not frequencies or (count is not None and count != len(frequencies)):
        raise ValueError("Incomplete record or incorrect frequency count.")
    a, b = np.moveaxis(np.asarray(selected), -1, 0)
    if form == "ri":
        s = a + 1j*b
    else:
        with np.errstate(over="ignore", invalid="ignore"):
            magnitude = 10**(a/20) if form == "db" else a
            s = magnitude*np.exp(1j*np.deg2rad(b))
        if not np.isfinite(s).all():
            raise ValueError("Magnitude or phase out of range.")
    return np.asarray(frequencies), s


def _renormalize(s, refs, z0):
    # For real power-wave references, a' = A a + B b and b' = B a + A b.
    # A direct wave change avoids an intermediate impedance singularity
    # for ideal throughs and opens. Solve S' (A+B S) = B+A S on the right.
    ratio = np.sqrt(refs)/np.sqrt(z0)
    a, b = np.diag((ratio+1/ratio)/2), np.diag((ratio-1/ratio)/2)
    try:
        out = np.linalg.solve((a+b@s).swapaxes(1,2), (b+a@s).swapaxes(1,2)).swapaxes(1,2)
    except np.linalg.LinAlgError as exc:
        raise ValueError("Singular port renormalization.") from exc
    if not np.isfinite(out).all():
        raise ValueError("Nonfinite renormalized data.")
    return out


def read_info(path, order=None, z0=None):
    """Extract one pair, matching unused ports at their original real references."""
    path = Path(path)
    if not is_multiport(path):
        raise ValueError("Use .sNp or .ts with at least four single-ended ports.")
    if order is not None:
        check_order(order)
    with path.open(encoding="utf-8-sig") as stream:
        lines = _lines(stream)
        scale, form, count, info = _header(lines, path.suffix.lower())
        if order is None:
            if info["nports"] != 4:
                raise ValueError("Multiport selection requires explicit --order near+ near- far+ far-.")
            order = [1,2,3,4]
        if max(order) > info["nports"]:
            raise ValueError("Requested port exceeds the port count.")
        info.update(order=list(order), matched_ports=[i for i in range(1, info["nports"]+1) if i not in order])
        refs = np.asarray(info["original_reference_ohm"])[np.asarray(order)-1]
        if z0 is None:
            if not np.all(refs == refs[0]):
                raise ValueError("Unequal selected references. Specify --z0 for renormalization.")
            z0 = float(refs[0])
        if isinstance(z0, bool) or not isinstance(z0, (int, float, np.floating)) or not np.isfinite(z0) or z0 <= 0:
            raise ValueError("Reference impedance must be positive.")
        info["renormalized"] = bool(np.any(refs != z0))
        f, s = _sweep(lines, scale, form, count, info)
    if info["renormalized"]:
        s = _renormalize(s, refs, z0)
    return f, s, float(z0), info


def write_v2(path, f, s, references):
    """Write a full matrix of single-ended waves already normalized to references."""
    f = np.asarray(f, float)
    s = np.asarray(s, complex)
    if f.ndim != 1 or not len(f) or f[0] < 0 or not np.isfinite(f).all() or np.any(np.diff(f) <= 0):
        raise ValueError("Expected increasing nonnegative frequencies.")
    if s.ndim != 3 or s.shape != (len(f), s.shape[1], s.shape[1]) or not np.isfinite(s).all():
        raise ValueError("Expected finite square scattering matrices.")
    n = s.shape[1]
    if not 4 <= n <= 4096 or Path(path).suffix.lower() not in (".ts", f".s{n}p"):
        raise ValueError("Provide .ts or the matching port count for 4 to 4096 ports.")
    if np.iscomplexobj(references):
        raise ValueError("Expected real references.")
    refs = np.broadcast_to(np.asarray(references, float), (n,))
    if not np.isfinite(refs).all() or min(refs) <= 0:
        raise ValueError("Expected positive finite port references.")
    with Path(path).open("w", encoding="ascii", newline="\n") as stream:
        stream.write(f"[Version] 2.0\n# Hz S RI R 50\n[Number of Ports] {n}\n")
        stream.write(f"[Number of Frequencies] {len(f)}\n[Reference] ")
        stream.write(" ".join(f"{z:.17g}" for z in refs))
        stream.write("\n[Matrix Format] Full\n[Network Data]\n")
        for hz, matrix in zip(f, s):
            stream.write(f"{hz:.17g} ")
            for row in matrix:
                for start in range(0, n, 4):
                    stream.write(" ".join(f"{z.real:.17g} {z.imag:.17g}" for z in row[start:start+4])+"\n")
        stream.write("[End]\n")
