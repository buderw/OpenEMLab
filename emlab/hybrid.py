"""Partition a common routed bank at user planes or around clustered drills."""
import math
import shapely as sh
from .board import Board, _positive


def expand(item):
    common={k:item[k] for k in ("board","nets","reference_net")}
    if len(common["nets"])!=8 or any(len(pair)!=2 for pair in common["nets"]):
        raise ValueError("Hybrid requires eight ordered pairs.")
    signals={n for pair in common["nets"] for n in pair}
    if len(signals)!=16 or common["reference_net"] in signals:
        raise ValueError("Hybrid requires distinct signals and reference.")
    for key in ("via_padstacks","thickness_mm_by_layer","er","tan_delta","dielectric_model"):
        if key in item:
            common[key]=item[key]
    allowed={"type","name","bounds_mm","windows_mm","via_margin_mm","line","window"}
    if set(item)-allowed-set(common):
        raise ValueError("Unsupported hybrid settings. Put model options in line or window.")
    x0,y0,x1,y1=item["bounds_mm"]
    if not all(math.isfinite(v) for v in (x0,y0,x1,y1)) or x1<=x0 or y1<=y0:
        raise ValueError("Expected finite increasing hybrid bounds.")
    board=Board(common).build(signals|{common["reference_net"]})
    area=sh.box(x0,y0,x1,y1)
    vias=[v for v in board.barrels if v.net in signals and v.bore.intersects(area)]
    if "windows_mm" in item:
        if "via_margin_mm" in item:
            raise ValueError("Choose automatic via margins or explicit windows.")
        spans=item["windows_mm"]
    else:
        margin=_positive(item["via_margin_mm"],"via_margin_mm")
        spans=[]
        for x in sorted(v.center[0] for v in vias):
            if spans and x-margin<=spans[-1][1]:
                spans[-1][1]=x+margin
            else:
                spans.append([x-margin,x+margin])
    if not spans:
        raise ValueError("No hybrid transitions. Use a kicad section for uniform traces.")
    line=item.get("line",{})
    window=item.get("window",{})
    reserved={"er","tan_delta","dielectric_model","thickness_mm_by_layer"}|set(common)|{"type","bounds_mm","line_bounds_mm","name","nets","via_padstacks"}
    if reserved.intersection(line) or reserved.intersection(window):
        raise ValueError("Hybrid sections must share their board, planes and materials.")
    sections=[]
    name=item.get("name","PCB")
    def uniform(left,right):
        sections.append(dict(**common,**line,type="kicad",name=f"{name} line at {left:g} mm",
                             line_bounds_mm=[left,y0,right,y1]))
    start=x0
    for left,right in spans:
        if not start<left<right<x1:
            raise ValueError("Hybrid windows must be ordered, disjoint and strictly inside the routed span.")
        uniform(start,left)
        sections.append(dict(**common,**window,type="cutout",name=f"{name} window at {left:g} mm",
                             bounds_mm=[left,y0,right,y1]))
        start=right
    uniform(start,x1)
    for via in vias:
        if not any(sh.box(*s["bounds_mm"]).contains(via.bore) for s in sections if s["type"]=="cutout"):
            raise ValueError("Hybrid window misses a signal drill.")
    # Reject nonuniform remainders before any expensive Maxwell solve.
    from .routebank import extract
    for section in sections[::2]:
        extract(section)
    return sections
