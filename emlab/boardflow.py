"""Trace routed pairs, partition discontinuities and extract a channel locally."""
import argparse
from collections import defaultdict
import json
from hashlib import sha256
from pathlib import Path

import shapely as sh

from . import hybrid, osfp, connectivity
from .board import Board, _arc_track, _items, _positive, _value, _xy


def trace(board, net, *, open_stubs=False):
    """Order trace primitives and barrel transitions by endpoint adjacency."""
    graph = defaultdict(list)
    edges = []

    def vertex(pt, layer):
        return (round(float(pt[0]),6),round(float(pt[1]),6),layer)

    def add(a,b,data):
        if a==b:
            raise ValueError(f"Degenerate route on {net}.")
        for v in (a,b):
            graph[v].append(len(edges))
        edges.append((a,b,data))

    for kind in ("segment","arc"):
        for row in _items(board.root,kind):
            if board.net(row)!=net:
                continue
            layer = str(_value(row,"layer"))
            a,b = (_xy(row,k) for k in ("start","end"))
            width = _positive(_value(row,"width"),"width")
            line = sh.LineString([a,b]) if kind=="segment" else _arc_track(row,min(.001,width/20))
            data = dict(kind=kind,width_mm=width,length_mm=line.length)
            if kind=="arc":
                data["mid_mm"] = list(_xy(row,"mid"))
            add(vertex(a,layer),vertex(b,layer),data)
    if open_stubs:
        # Some exports draw a trunk as a single stroke past a tee.
        # Split it at same-layer endpoints without editing the copper.
        candidates=list(graph)
        original=edges[:]
        graph.clear()
        edges.clear()
        for a,b,data in original:
            if data["kind"]!="segment":
                add(a,b,data)
                continue
            line=sh.LineString([a[:2],b[:2]])
            split=[v for v in candidates if v[2]==a[2] and v not in (a,b)
                   and line.distance(sh.Point(v[:2]))<1e-7]
            split.sort(key=lambda v:line.project(sh.Point(v[:2])))
            for first,last in zip([a,*split],[*split,b]):
                add(first,last,dict(data,length_mm=sh.Point(first[:2]).distance(sh.Point(last[:2]))))
    land_counts=defaultdict(int)
    for via in board.barrels:
        if via.net==net:
            for layer in via.land_layers:
                land_counts[vertex(via.center,layer)]+=1
    terminals={vertex(p.centroid.coords[0],layer)
               for (owner,layer),p in board.contacts.values() if owner==net}
    for via in board.barrels:
        if via.net!=net:
            continue
        touches = [vertex(via.center,l) for l in via.land_layers if vertex(via.center,l) in graph
                   or land_counts[vertex(via.center,l)]>1 or vertex(via.center,l) in terminals]
        if len(touches)!=2:
            raise ValueError(f"{net} needs two routed land connections on {via.name}.")
        add(*touches,dict(kind="via",name=via.name,land_layers=via.land_layers,
                          backdrills=via.backdrills,pad_diameters_mm=via.pad_diameters_mm))
    ends = sorted(v for v,e in graph.items() if len(e)==1)
    if open_stubs and len(ends)>2:
        if ends[0][0]==ends[1][0] or ends[-1][0]==ends[-2][0]:
            raise ValueError("Open stubs need unique left and right channel endpoints.")
        if len(edges)!=len(graph)-1:
            raise ValueError("Open stubs must form a tree.")
        parents={ends[0]:None}
        queue=[ends[0]]
        for v in queue:
            for i in graph[v]:
                a,b,_=edges[i]
                other=b if a==v else a
                if other not in parents:
                    parents[other]=(v,i)
                    queue.append(other)
        if len(parents)!=len(graph):
            raise ValueError("Disconnected stub graph.")
        current=ends[-1]
        trunk=set()
        while parents[current]:
            current,i=parents[current]
            trunk.add(i)
        branches=[dict(data,start=a,end=b) for i,(a,b,data) in enumerate(edges) if i not in trunk]
        if any(row["kind"]=="via" for row in branches) or terminals-set((ends[0],ends[-1])):
            raise ValueError("Open stubs require bare, unloaded tracks without branch vias or interior pins.")
        for v in graph:
            graph[v]=[i for i in graph[v] if i in trunk]
        ends=[ends[0],ends[-1]]
    else:
        branches=[]
    if len(ends)!=2 or any(len(e)>2 for e in graph.values()):
        raise ValueError(f"Expected one unbranched centerline path on {net}.")
    current = ends[0]
    path = []
    visited = set()
    while current!=ends[1]:
        choices = [i for i in graph[current] if i not in visited]
        if len(choices)!=1:
            raise ValueError(f"Ambiguous route on {net}.")
        index = choices[0]
        visited.add(index)
        a,b,data = edges[index]
        nxt = b if a==current else a
        path.append(dict(data,start=current,end=nxt))
        current = nxt
    if len(visited)+len(branches)!=len(edges):
        raise ValueError(f"Detached centerline on {net}.")
    return dict(endpoints=ends,primitives=path,open_stubs=branches,
                trace_length_mm=sum(p.get("length_mm",0) for p in path))


def _source(source, folder):
    if isinstance(source,str):
        return source
    options = dict(source)
    fmt = options.pop("format")
    if fmt=="ipc":
        from . import ipc
        ipc.solve(options,folder)
    elif fmt=="gerber":
        from . import gerber
        gerber.solve(dict(options,recover_tracks=True),folder)
    elif fmt=="edb":
        from . import edbbridge
        if set(options)-{"file","settings","backend","version","host","port"}:
            raise ValueError("Unknown EDB source setting.")
        edbbridge.convert(options.pop("file"),folder,settings=options.pop("settings",{}),**options)
    else:
        raise ValueError("Provide a KiCad file or an ipc, gerber or edb board object.")
    return str(folder/"imported.kicad_pcb")


def plan(spec, folder):
    options = dict(spec)
    channel = {k:options.pop(k) for k in ("baud_GBd","frequency_hz","start_hz","stop_hz",
                "points","z0_ohm","labels","reference","via_convergence","plane_coupling") if k in options}
    source=options["board"]
    options["board"] = _source(source,Path(folder)/"import")
    if "backdrill_files" in options:
        from .excellon import backdrills
        if not isinstance(source,dict) or source["format"] not in ("ipc","gerber"):
            raise ValueError("Backdrill files require IPC or Gerber source coordinates.")
        inventory=json.loads((Path(folder)/"import"/"via_inventory.json").read_text(encoding="utf8"))
        options["via_padstacks"]=backdrills(inventory,options.pop("backdrill_files"),options.get("via_padstacks"))
    pairs = options["nets"]
    if not pairs or any(not isinstance(pair,list) or len(pair)!=2 for pair in pairs):
        raise ValueError("Supply ordered [P,N] pairs.")
    names = [n for pair in pairs for n in pair]
    if len(set(names+[options["reference_net"]]))!=len(names)+1:
        raise ValueError("Expected distinct signals and reference.")
    board = Board(options)
    board.build(set(board.inventory()["named_nets"]))
    audit = connectivity.inventory(board)
    if set(names).intersection(audit["split_nets"]) or audit["excluded"]:
        raise ValueError("Resolve split signal nets and unsupported features first.")
    stubs=options.pop("open_stubs",False)
    if type(stubs)!=bool:
        raise ValueError("open_stubs must be boolean.")
    angle=options.pop("route_angle_deg",0)
    original=board.digest
    if angle!="auto" and type(angle) not in (int,float):
        raise ValueError("Use numerical route_angle_deg or auto.")
    if angle:
        from .route_frame import frame_angle,rotate,check_geometry
        initial={n:trace(board,n,open_stubs=stubs) for n in names} if angle=="auto" else {}
        angle=frame_angle(initial,angle)
        original_board=board
        options["board"]=rotate(board,angle,folder)
        board=Board(options)
        board.build(set(board.inventory()["named_nets"]))
        check_geometry(original_board,board,angle)
    paths = {net:trace(board,net,open_stubs=stubs) for net in names}
    via_coupling=options.pop("via_coupling",None)
    def finish(sections):
        channel.update(lanes=len(pairs),sections=sections)
        data=dict(sha256=board.digest,source_sha256=original,route_angle_deg=angle,routes=paths,channel=channel)
        if via_coupling is not None:
            from .via_coupling import configure
            if "plane_coupling" in channel:
                raise ValueError("Use one plane coupling model.")
            channel["internal_plane"],data["via_contacts"]=configure(via_coupling,board,paths,sections,angle)
        return data
    margin = _positive(options.pop("feature_margin_mm",.35),"feature_margin_mm")
    clearance = _positive(options.pop("side_margin_mm",1.),"side_margin_mm")
    launches = options.pop("launch_ports",{})
    if set(launches)-{"near","far"}:
        raise ValueError("Choose near or far launches.")
    signal = sh.union_all([p for (net,_),p in board.copper.items() if net in paths])
    left,low,right,high = signal.bounds
    start = max(p["endpoints"][0][0] for p in paths.values())
    stop = min(p["endpoints"][1][0] for p in paths.values())
    x0,y0,x1,y1 = options.pop("bounds_mm",[left-clearance if "near" in launches else start,
        low-clearance,right+clearance if "far" in launches else stop,high+clearance])
    common = {k:v for k,v in options.items() if k not in ("line","window")}
    if set(common)-{"board","nets","reference_net","via_padstacks","thickness_mm_by_layer",
                    "er","tan_delta","dielectric_model","reference_hz","relaxation_low_hz","relaxation_high_hz"}:
        raise ValueError("Unknown boardflow setting.")
    window = hybrid._options(options,"window",hybrid._WINDOW)
    line = hybrid._options(options,"line",hybrid._LINE)
    # A purely straight bank can be extracted along any orientation.
    if (not launches and "bounds_mm" not in spec and not board.contacts and not board.barrels
            and all(row["kind"]=="segment" for p in paths.values() for row in p["primitives"])):
        from .routebank import extract
        section = dict(common,**line,type="kicad")
        try:
            extract(section)
        except ValueError:
            pass  # Non-collinear segments require full-wave windows.
        else:
            return finish([section])
    area = sh.box(x0,y0,x1,y1)
    if x0>=x1 or y0>=y1 or low<=y0 or high>=y1:
        raise ValueError("Use increasing X with all signal copper inside lateral bounds.")
    features = hybrid._features(board,set(names),area,margin)
    for path in paths.values():
        for row in path["open_stubs"]:
            xs=[row["start"][0],row["end"][0]]
            if row["kind"]=="arc":
                arc=_arc_track(["arc",["start",*row["start"][:2]],["mid",*row["mid_mm"]],
                                ["end",*row["end"][:2]]],.001)
                xs=arc.bounds[::2]
            halo=margin+row["width_mm"]/2
            features.append([min(xs)-halo,max(xs)+halo])
    # Include actual reference void extents so a join cannot cut an antipad.
    for (net,layer),plane in board.copper.items():
        if net!=options["reference_net"]:
            continue
        for part in sh.get_parts(plane):
            for ring in getattr(part,"interiors",()):
                hole = sh.Polygon(ring)
                if area.intersects(hole):
                    features.append([hole.bounds[0]-margin,hole.bounds[2]+margin])
    spans = []
    for a,b in sorted(features):
        a,b = round(a,6),round(b,6)
        if spans and a<=spans[-1][1]+1e-6:
            spans[-1][1] = max(spans[-1][1],b)
        else:
            spans.append([a,b])
    terminal = {}
    for end in launches:
        idx = 0 if end=="near" else -1
        if not spans or len(launches[end])!=len(names):
            raise ValueError("Expected a terminal cluster and one launch pin per signal.")
        for net,row in zip(names,launches[end]):
            if not isinstance(row,dict) or row.get("pin") not in board.contacts:
                raise ValueError("Choose an existing SMD launch pin.")
            key,pad = board.contacts[row["pin"]]
            x,y,l = paths[net]["endpoints"][idx]
            if key!=(net,l) or not pad.covers(sh.Point(x,y)):
                raise ValueError("Launch pad must terminate its named route.")
        a,b = spans.pop(idx)
        if end=="near":
            terminal[end]=[x0,y0,b,y1]
            x0=b
        else:
            terminal[end]=[a,y0,x1,y1]
            x1=a
    if x0>=x1:
        raise ValueError("Overlapping end windows. Use one full-wave cutout.")
    bounds = [x0,y0,x1,y1]
    if spans:
        sections = hybrid.expand(dict(options,bounds_mm=bounds,windows_mm=spans),lanes=len(pairs))
    else:
        sections = [dict(common,**line,type="kicad",line_bounds_mm=bounds)]
        hybrid._validate_geometry(board,sections,set(names))
    for end,box in terminal.items():
        section = dict(common,**window,type="cutout",bounds_mm=box,launch_ports={end:launches[end]})
        from . import cutout,routebank
        adjacent = sections[0 if end=="near" else -1]
        uniform = routebank.extract(adjacent)
        join = "far" if end=="near" else "near"
        hybrid._join(section,join,uniform,board.copper)
        _,metal,_,_,_ = cutout._geometry(dict(section,nets=names))
        hybrid._join(section,join,uniform,metal)
        sections.insert(0 if end=="near" else len(sections),section)
    for path in paths.values():
        for row in path["open_stubs"]:
            if not any(s["type"]=="cutout" and all(s["bounds_mm"][0]<p[0]<s["bounds_mm"][2]
                       for p in (row["start"],row["end"])) for s in sections):
                raise ValueError("An open stub must lie wholly inside a Maxwell window.")
    return finish(sections)


def solve(spec,out,*,plan_only=False):
    folder = Path(out)
    folder.mkdir(parents=True,exist_ok=True)
    data = plan(spec,folder)
    (folder/"route_plan.json").write_text(json.dumps(data,indent=2,allow_nan=False),encoding="utf8")
    source = Path(data["channel"]["sections"][0]["board"])
    if sha256(source.read_bytes()).hexdigest()!=data["sha256"]:
        raise ValueError("Board changed during route planning.")
    if plan_only:
        return data
    result = osfp.solve(data["channel"],folder)
    if sha256(source.read_bytes()).hexdigest()!=data["sha256"]:
        raise ValueError("Board changed during extraction. Discard this run.")
    return result


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("job",type=Path)
    parser.add_argument("-o","--output",required=True,type=Path)
    parser.add_argument("--plan-only",action="store_true",help="Import and check sections without solving fields")
    args = parser.parse_args()
    solve(json.loads(args.job.read_text(encoding="utf8")),args.output,plan_only=args.plan_only)
