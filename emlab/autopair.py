"""Automatic uniform line and full-wave discontinuity cascade for one routed pair."""
from hashlib import sha256
from pathlib import Path

import numpy as np
import skrf as rf

from . import cutout, hybrid, pair, routes


def solve(spec):
    grid = {"frequency_hz","start_hz","stop_hz","points","z0_ohm","loss_mask"}
    f = pair._frequencies(spec)
    if len(f) < 2 or f[0] <= 0:
        raise ValueError("Use at least two positive frequencies for hybrid channels.")
    z = pair._number(spec, "z0_ohm", 50, minimum=1e-6, maximum=1e6)
    board = Path(spec["board"])
    digest = sha256(board.read_bytes()).hexdigest()
    sections = hybrid.expand({k:v for k,v in spec.items() if k not in grid}, single=True)
    plan = []
    warnings = ["Ideal modal joins. Check sensitivity to window boundaries, port profiles and mesh.",
                "Only the selected rectangle is modeled. Inspect adjacent returns and omitted aggressors."]
    channel = None
    for section in sections:
        settings = dict(section, frequency_hz=f.tolist(), z0_ohm=z)
        if section["type"] == "kicad":
            params = routes.extract(settings)
            result = pair.solve(params)
            detail = dict(method="quasi-TEM", bounds_mm=section["line_bounds_mm"],
                          layer=params["route_metadata"]["layer"], length_mm=params["length_mm"],
                          gap_mm=params["gap_mm"], width_mm=params["width_mm"],
                          impedance_diff_ohm=result["impedance_diff_ohm"])
        else:
            result = cutout.solve(settings)
            detail = dict(method="Maxwell", bounds_mm=section["bounds_mm"],
                          near_layers=section["near_layers"], far_layers=section["far_layers"],
                          mesh=result["mesh"], max_relative_residual=result["max_relative_residual"])
        if sha256(board.read_bytes()).hexdigest() != digest:
            raise ValueError("Board changed during channel extraction.")
        if not np.array_equal(f, result["frequency_hz"]) or z != result["z0_ohm"]:
            raise ValueError("Inconsistent section grid or impedance.")
        s = np.asarray(result["s_real"])+1j*np.asarray(result["s_imag"])
        block = rf.Network(f=f, f_unit="hz", s=s, z0=z)
        try:
            channel = block if channel is None else rf.network.cascade(channel, block)
        except np.linalg.LinAlgError as error:
            raise ValueError("Singular internal port connection.") from error
        if not np.isfinite(channel.s).all():
            raise ValueError("Nonfinite hybrid response.")
        plan.append(detail)
        warnings.extend(result.get("warnings", []))
    return dict(frequency_hz=f.tolist(), z0_ohm=z, s_real=channel.s.real.tolist(),
                s_imag=channel.s.imag.tolist(), port_order=["near+","near-","far+","far-"],
                route_plan=dict(board=str(board), sha256=digest, nets=spec["nets"], sections=plan),
                section_inputs=sections, warnings=list(dict.fromkeys(warnings)))
