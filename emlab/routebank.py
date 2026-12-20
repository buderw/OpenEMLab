"""Recover one uniform, coupled bank of differential pairs from saved KiCad copper."""
from __future__ import annotations

import numpy as np
import shapely as sh

from . import routes
from .board import Board, GRID


def extract(spec: dict) -> dict:
    """Return bundle.solve inputs in the supplied physical [P, N] lane order."""
    pairs = spec.get('nets')
    ref = spec.get('reference_net')
    if (not isinstance(pairs, list) or not 1 <= len(pairs) <= 1024 or
            any(not isinstance(pair, list) or len(pair) != 2 for pair in pairs)):
        raise ValueError("Expected a list of 1 to 1024 [P, N] net pairs")
    names = [net for pair in pairs for net in pair]
    if (not all(isinstance(s, str) and s.strip() for s in [*names, ref]) or
            len(set([*names, ref])) != len(names) + 1):
        raise ValueError("Expected distinct signal and reference nets")
    if spec.get('lanes', len(pairs)) != len(pairs):
        raise ValueError("lanes must match the number of net pairs")
    if 'pair_gap_mm' in spec:
        raise ValueError("pair_gap_mm is derived from board copper")

    board = Board(spec).build(set([*names, ref]))
    lines = [routes._line(board, name, spec.get("line_bounds_mm")) for name in names]
    layer, width, start, end = lines[0]
    if any(trace_layer != layer or w != width for trace_layer, w, _, _ in lines):
        raise ValueError("All traces must share one layer and width")
    near = np.array([line[2] for line in lines])
    far = np.array([line[3] for line in lines])
    axis = (end - start) / np.linalg.norm(end - start)
    if (np.max(np.abs((near - start) @ axis)) > GRID or
            np.max(np.linalg.norm((far - near) - (end - start), axis=1)) > 2 * GRID):
        raise ValueError("All traces must be parallel with aligned ends and equal lengths")

    normal = np.array([-axis[1], axis[0]])
    offsets = (near - start) @ normal
    normal *= np.sign(offsets[1])
    pitch = np.diff(offsets) * np.sign(offsets[1])
    if np.any(pitch <= width):
        raise ValueError("Provide separated traces in physical P,N,P,N order")
    # Bound absolute displacement too, so rounding cannot accumulate across lanes.
    expected = np.r_[0., np.cumsum(np.resize(pitch[:2], len(pitch)))]
    if any(np.max(np.abs((points - origin) @ normal - expected)) > 2 * GRID
           for points, origin in ((near, start), (far, end))):
        raise ValueError("All lanes must have uniform intra-pair and inter-pair gaps")

    # Use the outer conductors to check stackup and reference continuity across
    # the whole bank, including the spaces between lanes and the outer margins.
    params = routes.extract(dict(spec, nets=[names[0], names[-1]]))
    meta = params['route_metadata']
    if meta['sha256'] != board.digest:
        raise ValueError("Board changed during extraction")
    params.update(lanes=len(pairs), gap_mm=round(float(pitch[0] - width), 12),
                  pair_gap_mm=round(float(pitch[1 if len(pairs)>1 else 0] - width), 12))
    plies = [params['below_layers']]
    if params['kind'] == 'stripline':
        plies.append(params['above_layers'])
    mask = params['above_layers'] if meta['include_mask'] else []
    margin = normal * (width / 2 + 3 * max(params['height_mm'], params.get('top_height_mm', 0)))
    region = sh.Polygon([start - margin, end - margin, far[-1] + margin, near[-1] + margin])
    meta.update(nets=pairs, ports_xy_mm=np.vstack((near, far)).tolist(),
                warnings=routes._diagnostics(board, layer, names, ref, region, plies, spec, mask))
    if 'face_roughness' in spec:
        meta['overrides'].append('face_roughness')
    return params
