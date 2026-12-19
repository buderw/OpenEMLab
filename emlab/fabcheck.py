"""Compile current budgets and fabrication limits into KiCad custom rules."""
import csv
import math
from pathlib import Path
import re

from . import report
from .board import Board, _items, _positive, _value, _xy


def _up(value):
    """Round required dimensions up to the next micron."""
    return math.ceil(value*1000-1e-11)/1000


def width_mm(current, rise, thickness, internal):
    """Inverse of legacy IPC-2221 current equation with area in square mils."""
    k = .024 if internal else .048
    if current > (17.5 if internal else 35) or rise > 100:
        raise ValueError("Current or temperature rise outside sizing range")
    area = (current/(k*rise**.44))**(1/.725)
    width = area*.0254**2/thickness
    if width > 10:
        raise ValueError("Calculated width exceeds 10 mm sizing range")
    return width


def solve(spec, out=None):
    if set(spec)-{"board","min_width_mm","min_drill_mm","min_ring_mm","max_aspect","budgets"}:
        raise ValueError("Unknown fabrication setting")
    board = Board(spec)
    if not board.z or not all(re.fullmatch(r"(F|B|In[0-9]+)\.Cu", layer) for layer in board.layers):
        raise ValueError("Supply complete stackup with standard KiCad copper layers")
    minimum, drill, ring = [_up(_positive(spec[k], k))
                            for k in ("min_width_mm","min_drill_mm","min_ring_mm")]
    ratio = _positive(spec["max_aspect"], "max_aspect")
    rules = ["(version 1)",
             f'(rule "Minimum routing width" (constraint track_width (min {minimum:.3f}mm)))',
             '(rule "Via fabrication" (condition "A.Type == \'Via\'")',
             f'  (constraint hole_size (min {drill:.3f}mm))',
             f'  (constraint annular_width (min {ring:.3f}mm)))']
    table = {}
    for budget in spec.get("budgets", []):
        if set(budget) != {"net","current_A","rise_C"}:
            raise ValueError("Budget requires net, current_A and rise_C")
        net = budget["net"]
        if (not isinstance(net,str) or not re.fullmatch(r"[A-Za-z0-9_./+:-]+", net)
                or net not in board.net_names.values() or net in table):
            raise ValueError("Use unique declared nets without wildcards or quotes")
        current = _positive(budget["current_A"],"current_A")
        rise = _positive(budget["rise_C"],"rise_C")
        table[net] = {}
        for layer in board.layers:
            t = _positive(board.thickness[layer],"thickness")
            internal = layer not in ("F.Cu","B.Cu")
            thermal = width_mm(current, rise, t, internal)
            limit = max(minimum, _up(thermal))
            table[net][layer] = dict(foil_mm=t, internal=internal, calculated_mm=thermal,
                                     minimum_mm=limit, matched=0)
            rules.extend([f'(rule "Width {net} {layer}"',
                          f'  (condition "A.NetName == \'{net}\' && A.Layer == \'{layer}\'")',
                          f'  (constraint track_width (min {limit:.3f}mm)))'])

    rows = []
    def check(item, net, layer, xy, test, actual, required, maximum=False):
        margin = required-actual if maximum else actual-required
        rows.append(dict(item=item, net=net, layer=layer, x_mm=xy[0], y_mm=xy[1],
                         test=test, actual=actual, limit=required, margin=round(margin,12),
                         failed=margin < -1e-12))

    for kind in ("segment","arc"):
        for i, item in enumerate(_items(board.root,kind),1):
            net = board.net(item)
            layer = str(_value(item,"layer"))
            if layer not in board.layers:
                raise ValueError("Undeclared routing layer")
            rule = table.get(net,{}).get(layer)
            if rule:
                rule["matched"] += 1
            check(f"{kind}{i}", net, layer, _xy(item,"start"), "min_width_mm",
                  _positive(_value(item,"width"),"width"), rule["minimum_mm"] if rule else minimum)

    for i,item in enumerate(_items(board.root,"via"),1):
        via = board._via(item,f"via{i}",{})
        if via.backdrill or via.layers != via.land_layers:
            raise ValueError("Use continuous via stacks with lands on each layer")
        a,b = via.layers[0],via.layers[-1]
        depth = abs(board.z[b]-board.z[a]) + (board.thickness[a]+board.thickness[b])/2
        check(via.name,via.net,a+"-"+b,via.center,"min_drill_mm",via.drill,drill)
        check(via.name,via.net,a+"-"+b,via.center,"max_aspect",depth/via.drill,ratio,True)
        for layer, diameter in via.pad_diameters_mm.items():
            check(via.name,via.net,layer,via.center,"min_ring_mm",(diameter-via.drill)/2,ring)

    warnings = ["Legacy IPC-2221 width estimate assumes full budget current in each selected track.",
                "Checks cover tracks and vias only. Aspect ratio is checked locally and excluded from KiCad export."]
    for name, layers in table.items():
        if not any(r["matched"] for r in layers.values()):
            warnings.append(f"No routed tracks for {name}. Rules generated for future routing.")
    if not rows:
        warnings.append("No geometry tested.")
    count = sum(r["failed"] for r in rows)
    result = dict(headline=f"{count} violations across {len(rows)} fabrication checks",
                  violations=count, checks=len(rows), width_rules=table, warnings=warnings,
                  failures=[r for r in rows if r["failed"]], assumptions=spec)
    if out:
        out = Path(out)
        out.mkdir(exist_ok=True, parents=True)
        (out/"fabrication.kicad_dru").write_text("\n".join(rules)+"\n",encoding="utf8")
        with (out/"findings.csv").open("w",newline="",encoding="utf8") as stream:
            writer = csv.DictWriter(stream,fieldnames="item net layer x_mm y_mm test actual limit margin failed".split())
            writer.writeheader()
            writer.writerows(rows)
        charts = []
        for test in ("min_width_mm","min_drill_mm","min_ring_mm","max_aspect"):
            data = [r for r in rows if r["test"]==test]
            if len(data)>1:
                charts.append(dict(name=test,x=list(range(1,len(data)+1)),xunit="check",
                                   yunit="ratio" if test=="max_aspect" else "mm",
                                   lines={k:[r[k] for r in data] for k in ("actual","limit")}))
        report.render(out/"report.html","Fabrication constraints",result,charts)
    return result
