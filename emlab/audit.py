"""Length and flight-time audit for point-to-point KiCad DDR byte lanes."""
from __future__ import annotations

from collections import defaultdict
from html import escape
import json
import math
from pathlib import Path

from .board import Board, GRID, _items, _positive, _value, _xy


def _node(row, token, layer):
    return tuple(round(x / GRID) for x in _xy(row,token)) + (layer,)


def _arc_mm(row):
    a,b,c = (complex(*_xy(row,key)) for key in ("start","mid","end"))
    ab,ac = b-a,c-a
    cross = (ab.conjugate()*ac).imag
    if cross == 0:
        raise ValueError("Collinear arc definition")
    center = a + 0.5j*(abs(ac)**2*ab - abs(ab)**2*ac)/cross
    # Directed sweep from start to end passing the middle point, including major arcs.
    ratio = (c-center)/(a-center)
    sweep = (math.atan2(ratio.imag,ratio.real)*(1 if cross>0 else -1))%(2*math.pi)
    return abs(a-center)*sweep


def _chain(board, net, tracks, vias):
    """Require one connected chain of trace endpoints and vertical transitions."""
    adjacent = defaultdict(list)
    lengths = defaultdict(float)
    via_length = 0.
    unused_stub = 0.

    def join(a,b):
        if a == b:
            raise ValueError(f"{net} contains a zero-length track")
        adjacent[a].append(b)
        adjacent[b].append(a)

    for row in tracks:
        layer = str(_value(row,"layer"))
        if layer not in board.layers:
            raise ValueError(f"Unknown layer {layer}")
        a,b = (_node(row,k,layer) for k in ("start","end"))
        join(a,b)
        if str(row[0])=="arc":
            lengths[layer] += _arc_mm(row)
        else:
            lengths[layer] += math.dist(a[:2],b[:2])*GRID
    for via in vias:
        span = board._span(via)
        connections = [_node(via,"at",layer) for layer in span]
        used = [pos for pos in connections if pos in adjacent]
        if len(used)!=2:
            raise ValueError(f"{net} via must connect two routed layers at trace endpoints")
        join(*used)
        if any(layer not in board.z for layer in span):
            raise ValueError("Complete stackup or z_mm_by_layer needed for via delay")
        depths = [board.z[layer] for layer in span]
        if not all(math.isfinite(z) for z in depths) or any(x>=y for x,y in zip(depths,depths[1:])):
            raise ValueError("Via layer depths must increase down the stack")
        active = board.z[used[1][2]]-board.z[used[0][2]]
        via_length += active
        unused_stub += depths[-1]-depths[0]-active
    ends = [node for node,neighbors in adjacent.items() if len(neighbors)==1]
    if len(ends)!=2 or any(len(a)>2 for a in adjacent.values()):
        raise ValueError(f"{net} needs one point-to-point route without branches or gaps")
    visited = set()
    pending = [ends[0]]
    while pending:
        node = pending.pop()
        if node not in visited:
            visited.add(node)
            pending.extend(adjacent[node])
    if len(visited)!=len(adjacent):
        raise ValueError(f"{net} has disconnected route segments")
    return lengths,via_length,unused_stub


def _time(path,net,spec):
    lengths,via_length,unused_stub = path
    rates = spec["ps_per_mm_by_layer"]
    speed = spec.get("ps_per_mm_by_net",{}).get(net, {})
    delay = sum(length*_positive(speed.get(layer,rates.get(layer)),f"{net} {layer} ps/mm")
                for layer,length in lengths.items())
    if via_length:
        delay += via_length*_positive(spec.get("via_ps_per_mm"),"via_ps_per_mm")
    package = spec.get("package_delay_ps",{}).get(net,0.)
    if not isinstance(package,(int,float)) or package<0 or not math.isfinite(package):
        raise ValueError(f"Invalid package_delay_ps for {net}")
    return dict(length_mm=sum(lengths.values())+via_length,
                layer_lengths_mm=dict(lengths),via_mm=via_length,unused_stub_mm=unused_stub,
                board_delay_ps=delay,package_delay_ps=package,delay_ps=delay+package)


def _html(result):
    rows = []
    for name,path in result["paths"].items():
        status = {None:"—", True:"Within", False:"Outside"}[path.get("within_budget")]
        rows.append(f'<tr><th>{escape(name)}</th><td>{path["length_mm"]:.3f}</td>'
                    f'<td>{path["via_mm"]:.3f}</td><td>{path["board_delay_ps"]:.2f}</td>'
                    f'<td>{path["package_delay_ps"]:.2f}</td><td>{path["delay_ps"]:.2f}</td>'
                    f'<td>{path["skew_ps"]:+.2f}</td><td>{path["skew_ui"]:+.3f}</td>'
                    f'<td>{status}</td></tr>')
    notices = ''.join(f"<li>{escape(w)}</li>" for w in result["warnings"])
    return f"""<!doctype html><html lang="en"><meta charset="utf-8">
<title>Route audit</title><style>
body{{background:#f0f5f9;color:#13344a;font:16px/1.55 system-ui;margin:5% auto;padding:0 20px;max-width:1080px}}
table{{font-variant-numeric:tabular-nums;border-collapse:collapse;background:white;width:100%}}
td,th{{padding:10px;text-align:right;border-bottom:1px solid #dae5eb}}th:first-child{{text-align:left}}
thead{{background:#10344a;color:white}}div{{overflow:auto}}strong{{color:#066958}}
</style><body><h1>Byte lane flight times</h1>
<p>{result["rate_mtps"]:g} MT/s · {result["ui_ps"]:.3f} ps/UI ·
<strong>{result["max_abs_data_skew_ps"]:.2f} ps maximum absolute data skew</strong></p>
<p>The mean strobe arrival is {result["strobe_delay_ps"]:.2f} ps. The positive strobe
arrives {result["strobe_p_minus_n_ps"]:+.2f} ps relative to the negative strobe.
Positive skew means later than the strobe mean.</p>
<div><table><thead><tr><th>Net</th><th>Total mm</th><th>Via mm</th><th>Board ps</th>
<th>Package ps</th><th>Arrival ps</th><th>Skew ps</th><th>Skew UI</th><th>DQ budget</th>
</tr></thead><tbody>{''.join(rows)}</tbody></table></div>
<p>Lengths include vertical travel between used layers. The JSON summary contains
per-layer lengths, routing assumptions and any user-supplied limits.</p><ul>{notices}</ul></body></html>"""


def solve(spec, out=None):
    """Calculate delay using supplied per-layer propagation constants, in ps/mm."""
    dqs = spec["strobe_nets"]
    data = spec["data_nets"]
    if not isinstance(dqs,list) or len(dqs)!=2 or not isinstance(data,list) or not data:
        raise ValueError("Need strobe_nets [+,-] and at least one data net")
    names = dqs+data
    if any(not isinstance(n,str) or not n for n in names) or len(set(names))!=len(names):
        raise ValueError("Specify distinct, nonempty net names")
    rate = _positive(spec["rate_mtps"],"rate_mtps")
    ui = 1e6/rate
    board = Board(spec)
    tracks, vias = defaultdict(list),defaultdict(list)
    for kind in ("segment","arc","via","zone"):
        for row in _items(board.root,kind):
            net = board.net(row)
            if net not in names:
                continue
            if kind=="zone":
                raise ValueError(f"Zone on signal {net} is outside this point-to-point model")
            (vias if kind=="via" else tracks)[net].append(row)
    paths = {n:_time(_chain(board,n,tracks[n],vias[n]),n,spec) for n in names}
    positive,negative = [paths[n]["delay_ps"] for n in dqs]
    strobe = (positive+negative)/2
    delta = positive-negative
    budgets = {key:_positive(spec[key],key) for key in ("max_dq_skew_ps","max_dqs_skew_ps") if key in spec}
    for net,path in paths.items():
        path["skew_ps"] = path["delay_ps"]-strobe
        path["skew_ui"] = path["skew_ps"]/ui
        if net in data and "max_dq_skew_ps" in budgets:
            path["within_budget"] = abs(path["skew_ps"])<=budgets["max_dq_skew_ps"]
    worst = max(data,key=lambda n:abs(paths[n]["skew_ps"]))
    notices = ["Flight times use supplied ps/mm. Check the board DRC before using centerline lengths.",
               "Endpoint graph only. Pad launches, coupling, reflections, stubs and training are excluded.",
               "The strobe delay is the mean of its two paths. Any limits are user budgets, not DDR compliance."]
    if any(p["unused_stub_mm"]>GRID for p in paths.values()):
        notices.append("Via stubs present. Their lengths are reported separately from active travel.")
    result = dict(rate_mtps=rate,ui_ps=ui,board_sha256=board.digest,paths=paths,
                  strobe_delay_ps=strobe,strobe_p_minus_n_ps=delta,worst_data_net=worst,
                  max_abs_data_skew_ps=abs(paths[worst]["skew_ps"]),
                  warnings=notices,assumptions=spec)
    if "max_dqs_skew_ps" in budgets:
        result["strobe_within_budget"] = abs(delta)<=budgets["max_dqs_skew_ps"]
    if "max_dq_skew_ps" in budgets:
        result["data_within_budget"] = all(paths[n]["within_budget"] for n in data)
    if out is not None:
        out = Path(out)
        out.mkdir(exist_ok=True,parents=True)
        (out/"report.html").write_text(_html(result),encoding="utf-8")
        if "timing" in spec:
            timing = dict(spec["timing"],rate_mtps=rate,strobe={"delay_ps":strobe},
                          data={n:{"delay_ps":paths[n]["delay_ps"]} for n in data})
            (out/"timing.json").write_text(json.dumps(timing,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    return result
