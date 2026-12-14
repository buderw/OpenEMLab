"""Extract a uniform coupled-line model from straight KiCad trace centerlines."""
from __future__ import annotations

import math
import numpy as np
import shapely as sh
from .board import Board, GRID, _get, _items, _positive, _value, _xy


def _line(board, net, bounds=None):
    if bounds is not None:
        x0,y0,x1,y1=bounds
        box=sh.box(*bounds)
        parts=[(layer,copper.intersection(box)) for (n,layer),copper in board.copper.items()
               if n==net and copper.intersection(box).area>0]
        if len(parts)!=1:
            raise ValueError(f"Expected a single signal layer in the line interval for {net}")
        layer,shape=parts[0]
        a,lo,b,hi=shape.bounds
        if (abs(a-x0)>GRID or abs(b-x1)>GRID or lo<=y0 or hi>=y1 or
                not shape.equals(sh.box(a,lo,b,hi))):
            raise ValueError(f"Nonuniform copper on {net}. Enlarge the 3D window.")
        y=(lo+hi)/2
        return layer,round(hi-lo,9),np.array([x0,y]),np.array([x1,y])
    segments = [s for s in _items(board.root, "segment") if board.net(s) == net]
    if not segments:
        raise ValueError(f"No segments on {net}")
    if any(board.net(s)==net for kind in ('via','arc','zone') for s in _items(board.root,kind)):
        raise ValueError(f"{net} has vias, arcs or zones. A uniform line requires a straight run")
    if any(v.net==net for v in board.barrels):
        raise ValueError(f"Plated holes on {net} require a discontinuity model")
    layers = {str(_value(s,'layer')) for s in segments}
    widths = {_positive(_value(s,'width'),'trace width') for s in segments}
    if len(layers)!=1 or len(widths)!=1:
        raise ValueError(f"All segments on {net} must share one layer and width")
    xy = np.array([[_xy(s,'start'),_xy(s,'end')] for s in segments])
    origin, end = xy[0]
    direction = end-origin
    length = np.linalg.norm(direction)
    if length < GRID:
        raise ValueError("Zero-length segment")
    direction /= length
    # Normalize from left to right, or from top to bottom for vertical traces.
    if direction[0] < 0 or (direction[0]==0 and direction[1] < 0):
        direction *= -1
    normal = np.array([-direction[1],direction[0]])
    if np.max(np.abs((xy-origin)@normal)) > GRID:
        raise ValueError(f"Non-collinear segments on {net}")
    spans = np.sort((xy-origin)@direction,axis=1)
    spans = spans[np.argsort(spans[:,0])]
    if np.any(np.abs(spans[:-1,1]-spans[1:,0]) > GRID) or np.any(spans[:,1]-spans[:,0] < GRID):
        raise ValueError(f"Disconnected or overlapping segments on {net}")
    start = origin + spans[0,0]*direction
    stop = origin + spans[-1,1]*direction
    return layers.pop(), widths.pop(), start, stop


def _plies(row):
    """KiCad writes a bare addsublayer token between successive sets of properties."""
    groups = [[]]
    for token in row[2:]:
        if not isinstance(token, list):
            if str(token) != 'addsublayer':
                raise ValueError(f"Unknown stackup token {token} in {row[1]}")
            groups.append([])
            continue
        if str(token[0]) in ('add_sublayer', 'addsublayer'):
            raise ValueError(f"Expected bare addsublayer token in {row[1]}")
        groups[-1].append(token)
    for index, group in enumerate(groups, 1):
        name = f"{row[1]}#{index}"
        ply = [name, *group]
        for field in ('thickness', 'material', 'epsilon_r', 'loss_tangent',
                      'spec_frequency', 'dielectric_model'):
            if len(list(_items(ply, field))) > 1:
                raise ValueError(f"{name} has duplicate {field}. Check addsublayer separators")
        yield ply


def _material(ply, spec):
    name = ply[0]
    if _value(ply, 'material'):
        name += f" ({_value(ply, 'material')})"
    thickness = _positive(_value(ply, 'thickness'), f'{name} thickness')
    er = _positive(spec.get('er', _value(ply, 'epsilon_r')), f'{name} er')
    if er < 1:
        raise ValueError(f"{name} er must be at least 1")
    loss = spec.get('tan_delta', _value(ply, 'loss_tangent'))
    if loss is None:
        raise ValueError(f"Missing loss tangent on {name}. Set tan_delta explicitly for the study")
    if (isinstance(loss, bool) or not isinstance(loss, (int, float))
            or not math.isfinite(loss) or not 0 <= loss <= 1):
        raise ValueError(f"Invalid loss tangent on {name}")
    result = dict(name=name, thickness_mm=thickness, er=er, tan_delta=float(loss))
    model = str(_value(ply, 'dielectric_model', 'constant'))
    if model not in ('constant', 'djordjevic_sarkar') and 'dielectric_model' not in spec:
        raise ValueError(f"Unsupported dielectric model {model} on {name}")
    result['dielectric_model'] = spec.get(
        'dielectric_model', 'wideband' if model == 'djordjevic_sarkar' else 'constant')
    if result['dielectric_model'] not in ('constant', 'wideband'):
        raise ValueError(f"Unknown dielectric_model on {name}")
    if result['dielectric_model'] == 'wideband':
        reference = spec.get('reference_hz', _value(ply, 'spec_frequency'))
        if reference is not None:
            result['reference_hz'] = _positive(reference, f'{name} reference_hz')
        for key in ('relaxation_low_hz', 'relaxation_high_hz'):
            if key in spec:
                result[key] = _positive(spec[key], key)
    return result


def _dielectric(board, layer, reference, spec):
    """Preserve materials in trace-to-plane order, including back-side microstrip."""
    positions = {str(s[1]):i for i,s in enumerate(board.stack)}
    if layer not in positions or reference not in positions:
        raise ValueError("Missing signal or reference layer in stackup")
    lo,hi = sorted([positions[layer],positions[reference]])
    stack = board.stack[lo+1:hi]
    if not stack or any(str(row[1]).endswith(('.Cu', '.Mask', '.Paste', '.SilkS')) for row in stack):
        raise ValueError(f"Expected dielectric plies between {layer} and {reference}")
    plies = [_material(ply, spec) for row in stack for ply in _plies(row)]
    if positions[layer] > positions[reference]:
        plies.reverse()
    return plies


def _mask(board, layer, spec):
    name = layer.replace('.Cu', '.Mask')
    rows = [row for row in board.stack if str(row[1]) == name]
    if len(rows) != 1:
        raise ValueError(f"include_mask requires one {name} layer in the stackup")
    # Bulk laminate overrides should never silently replace mask properties.
    options = {k:v for k,v in spec.items() if k not in ('er','tan_delta')}
    layers = [_material(ply, options) for ply in _plies(rows[0])]
    if name == 'F.Mask':
        layers.reverse()
    return layers


def _diagnostics(board, layer, nets, ref, region, plies, spec, mask_layers):
    warnings = []
    if len(plies) == 1:
        mask = layer.replace('.Cu', '.Mask')
        if mask_layers:
            warnings.append(f"{mask} uses a planar layer of the saved thickness over the trace. "
                            "Openings, coating curvature and thickness variation are excluded.")
        elif any(str(row[1]) == mask for row in board.stack):
            warnings.append(f"{mask} is present in the stackup. The solver uses air above the trace.")
    elif 'gap_material' not in spec:
        lower, upper = plies[0][0], plies[1][0]
        if any(lower.get(k) != upper.get(k) for k in
               ('er', 'tan_delta', 'dielectric_model', 'reference_hz')):
            warnings.append("Different dielectrics touch the trace. The gap uses the nearest lower "
                            "ply. Supply gap_material if the trace surroundings differ.")
    launches = sum(key[0] in nets for key,_ in board.contacts.values())
    if launches:
        warnings.append(f"Excluded {launches} signal pad(s) and their launches from the uniform line.")
    coplanar = board.copper.get((ref, layer))
    if coplanar is not None and coplanar.intersects(region):
        warnings.append(f"Nearby coplanar {ref} on {layer} is excluded. Verify with a coplanar or 3D model.")
    excluded = {board.net(item) for kind in ('segment', 'arc', 'zone', 'via')
                for item in _items(board.root, kind)} - set(nets) - {ref, ''}
    if excluded:
        warnings.append(f"Excluded {len(excluded)} other routed or poured net(s). "
                        "Their coupling and reference-plane effects are outside the pair model.")
    if any(p['dielectric_model'] == 'wideband' and 'reference_hz' not in p
           for side in [*plies,mask_layers] for p in side):
        warnings.append("A wideband dielectric lacks spec_frequency. The model uses 1 GHz by default.")
    return warnings


def extract(spec: dict) -> dict:
    """Return a pair.solve input with trace dimensions, material data and provenance."""
    nets = spec['nets']
    ref = spec['reference_net']
    if (not isinstance(nets,list) or len(nets)!=2 or
            not all(isinstance(net,str) and net for net in [*nets,ref]) or
            len(set([*nets,ref]))!=3):
        raise ValueError("Expected distinct positive, negative and reference nets")
    if any(k in spec for k in ('width_mm','height_mm','thickness_mm','top_height_mm','gap_mm','length_mm','kind',
                              'above_layers','below_layers')):
        raise ValueError("Route dimensions are derived from board copper and stackup")
    board = Board(spec).build(set(nets+[ref]))
    if [str(row[1]) for row in board.stack if str(row[1]).endswith('.Cu')] != board.layers:
        raise ValueError("Board copper layer order must match the saved stackup")
    layer,w,p0,p1 = _line(board,nets[0],spec.get("line_bounds_mm"))
    other,w2,n0,n1 = _line(board,nets[1],spec.get("line_bounds_mm"))
    if layer!=other or w!=w2:
        raise ValueError("Pair must share one layer and width")
    length = float(np.linalg.norm(p1-p0))
    axis = (p1-p0)/length
    if np.linalg.norm((p1-p0)-(n1-n0))>2*GRID or abs((n0-p0)@axis)>GRID:
        raise ValueError("Pair must be parallel with aligned ends and equal lengths")
    delta = n0-p0
    distance = float(np.linalg.norm(delta))
    gap = _positive(distance-w,'gap_mm')
    cross = delta/distance
    i = board.layers.index(layer)
    refs = board.layers[max(0,i-1):i] + board.layers[i+1:i+2]
    if not refs:
        raise ValueError("Missing reference layer")
    # For stripline report the lower dielectric as height and upper as top_height.
    refs.reverse()
    dielectrics = [_dielectric(board,layer,plane,spec) for plane in refs]
    heights = [math.fsum(ply['thickness_mm'] for ply in side) for side in dielectrics]
    if not isinstance(spec.get('include_mask',False), bool):
        raise ValueError("include_mask must be boolean")
    if len(refs)==2 and spec.get('include_mask'):
        raise ValueError("include_mask requires an outer-layer microstrip")
    mask_layers = _mask(board,layer,spec) if spec.get('include_mask') else []
    if (any(k in spec for k in ('reference_hz','relaxation_low_hz','relaxation_high_hz'))
            and all(p['dielectric_model']=='constant' for side in [*dielectrics,mask_layers] for p in side)
            and spec.get('gap_material',{}).get('dielectric_model')!='wideband'):
        raise ValueError("Frequency overrides require a wideband dielectric")
    if len(refs) == 1 and not mask_layers and 'gap_material' in spec:
        raise ValueError("gap_material needs stripline or a planar mask")
    regions = []
    for plane,h in zip(refs,heights):
        halo = w/2+3*h
        region = sh.Polygon([p0-halo*cross,p1-halo*cross,n1+halo*cross,n0+halo*cross])
        regions.append(region)
        ground = board.copper.get((ref,plane))
        if ground is None or not ground.covers(region):
            raise ValueError(f"{plane} reference must cover the full run plus three dielectric heights on each side")
    params = {k:v for k,v in spec.items() if k in (
        'rho_ohm_m','z0_ohm','frequency_hz','start_hz','stop_hz','points',
        'cells_per_height','padding_heights','include_fields',
        'dielectric_model','reference_hz','relaxation_low_hz','relaxation_high_hz',
        'trace_roughness','plane_roughness','face_roughness','gap_material')}
    params.update(kind='stripline' if len(refs)==2 else 'microstrip',width_mm=w,gap_mm=gap,
                  height_mm=heights[0],thickness_mm=_positive(board.thickness.get(layer),'trace thickness'),
                  length_mm=length,below_layers=dielectrics[0])
    if len({(p['er'],p['tan_delta']) for side in [*dielectrics,mask_layers] for p in side}) == 1:
        # Preserve the original shorthand only when it describes the whole stack.
        params.update(er=dielectrics[0][0]['er'],tan_delta=dielectrics[0][0]['tan_delta'])
    if len(refs)==2:
        params.update(top_height_mm=heights[1], above_layers=dielectrics[1])
    elif mask_layers:
        params['above_layers'] = mask_layers
    notices = _diagnostics(board, layer, nets, ref, sh.union_all(regions), dielectrics, spec, mask_layers)
    params['route_metadata'] = dict(board=str(board.path),sha256=board.digest,nets=nets,
        reference_net=ref,layer=layer,reference_layers=refs,
        ports_xy_mm=[p0.tolist(),n0.tolist(),p1.tolist(),n1.tolist()],
        overrides=[k for k in ('er','tan_delta','thickness_mm_by_layer','dielectric_model',
            'reference_hz','relaxation_low_hz','relaxation_high_hz','trace_roughness',
            'plane_roughness','gap_material') if k in spec],
        warnings=notices,include_mask=bool(mask_layers),
        assumptions=['Uniform line between trace centerline ends. Pad launches excluded.',
                     'Other nets, plane edges and coplanar coupling excluded.'])
    return params
