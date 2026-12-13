"""Extract a uniform coupled-line model from straight KiCad trace centerlines."""
from __future__ import annotations

import math
import numpy as np
import shapely as sh
from .board import Board, GRID, _get, _items, _positive, _value, _xy


def _line(board, net):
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


def _dielectric(board, layer, reference, spec):
    positions = {str(s[1]):i for i,s in enumerate(board.stack)}
    if layer not in positions or reference not in positions:
        raise ValueError("Missing signal or reference layer in stackup")
    lo,hi = sorted([positions[layer],positions[reference]])
    stack = board.stack[lo+1:hi]
    if (len(stack)!=1 or _get(stack[0],'add_sublayer') or
            len(list(_items(stack[0],'thickness')))!=1):
        raise ValueError("Expected a single homogeneous dielectric between copper layers")
    row = stack[0]
    h = _positive(_value(row,'thickness'),'dielectric thickness')
    er = _positive(spec.get('er',_value(row,'epsilon_r')),'er')
    loss = spec.get('tan_delta',_value(row,'loss_tangent'))
    if loss is None:
        raise ValueError("Missing loss tangent. Set tan_delta explicitly for the study")
    if not math.isfinite(float(loss)) or float(loss)<0:
        raise ValueError("Invalid loss tangent")
    return h,er,float(loss)


def extract(spec: dict) -> dict:
    """Return a pair.solve input with trace dimensions, material data and provenance."""
    nets = spec['nets']
    ref = spec['reference_net']
    if (not isinstance(nets,list) or len(nets)!=2 or
            not all(isinstance(net,str) and net for net in [*nets,ref]) or
            len(set([*nets,ref]))!=3):
        raise ValueError("Expected distinct positive, negative and reference nets")
    if any(k in spec for k in ('width_mm','height_mm','thickness_mm','top_height_mm','gap_mm','length_mm','kind')):
        raise ValueError("Route dimensions are derived from board copper and stackup")
    board = Board(spec).build(set(nets+[ref]))
    layer,w,p0,p1 = _line(board,nets[0])
    other,w2,n0,n1 = _line(board,nets[1])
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
    height, er, loss = dielectrics[0]
    if any(d[1:]!=(er,loss) for d in dielectrics):
        raise ValueError("Stripline requires equal dielectric properties above and below")
    for plane,(h,_,_) in zip(refs,dielectrics):
        halo = w/2+3*h
        region = sh.Polygon([p0-halo*cross,p1-halo*cross,n1+halo*cross,n0+halo*cross])
        ground = board.copper.get((ref,plane))
        if ground is None or not ground.covers(region):
            raise ValueError(f"{plane} reference must cover the full run plus three dielectric heights on each side")
    params = {k:v for k,v in spec.items() if k in (
        'rho_ohm_m','z0_ohm','frequency_hz','start_hz','stop_hz','points',
        'cells_per_height','padding_heights','include_fields',
        'dielectric_model','reference_hz','relaxation_low_hz','relaxation_high_hz')}
    params.update(kind='stripline' if len(refs)==2 else 'microstrip',width_mm=w,gap_mm=gap,
                  height_mm=height,thickness_mm=_positive(board.thickness.get(layer),'trace thickness'),
                  length_mm=length,er=er,tan_delta=loss)
    if len(refs)==2:
        params['top_height_mm'] = dielectrics[1][0]
    params['route_metadata'] = dict(board=str(board.path),sha256=board.digest,nets=nets,
        reference_net=ref,layer=layer,reference_layers=refs,
        ports_xy_mm=[p0.tolist(),n0.tolist(),p1.tolist(),n1.tolist()],
        overrides=[k for k in ('er','tan_delta','thickness_mm_by_layer') if k in spec],
        assumptions=['Uniform line between trace centerline ends. Pad launches and mask excluded.',
                     'Other nets, plane edges, roughness and coplanar coupling excluded.'])
    return params
