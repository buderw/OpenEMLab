"""Rigid board coordinates for a bank with parallel access traces."""
from copy import deepcopy
from math import atan2, cos, degrees, radians, sin, isfinite
from pathlib import Path

import sexpdata
from .board import _get, _items


def frame_angle(paths, setting):
    if setting!="auto":
        if type(setting) not in (float,int) or not isfinite(setting):
            raise ValueError("route_angle_deg must be a finite angle or auto.")
        return setting
    angles=[]
    for path in paths.values():
        for row in (path["primitives"][0],path["primitives"][-1]):
            if row["kind"]!="segment":
                raise ValueError("Choose route_angle_deg explicitly for non-straight endpoints.")
            x,y,_=row["start"]
            u,v,_=row["end"]
            angles.append(degrees(atan2(v-y,u-x)))
    if any(abs(sin(radians(a-angles[0])))>1e-6 for a in angles):
        raise ValueError("Automatic rotation needs parallel lead sections.")
    return angles[0]


def transform(point, angle):
    a=radians(angle)
    x,y=point
    return [round(cos(a)*x+sin(a)*y,6),round(-sin(a)*x+cos(a)*y,6)]


def rotate(board,angle,folder):
    root=deepcopy(board.root)

    def move(node):
        if node:
            node[1:3]=transform(node[1:3],angle)

    def turn(at):
        if len(at)==3:
            at.append(0.)
        at[3]=float(at[3])+angle

    for kind in ("segment","arc","gr_line","gr_arc","gr_circle"):
        for item in _items(root,kind):
            for key in ("start","mid","end","center"):
                move(_get(item,key))
    for item in _items(root,"via"):
        move(_get(item,"at"))
    for fp in _items(root,"footprint"):
        at=_get(fp,"at")
        move(at)
        turn(at)
        for pad in _items(fp,"pad"):
            turn(_get(pad,"at"))
    # Endpoint coordinates rounded on import can differ by a nanometre
    # after rotation. Snap only almost-horizontal centerlines, moving
    # all incident track endpoints and via centers as one group.
    points={}
    for kind in ("segment","arc","via"):
        for item in _items(root,kind):
            for key in ("start","end","at"):
                node=_get(item,key)
                if node:
                    points.setdefault(tuple(node[1:3]),[]).append(node)
    for segment in _items(root,"segment"):
        a,b=(_get(segment,k) for k in ("start","end"))
        if 0<abs(a[2]-b[2])<=2.01e-6 and abs(a[1]-b[1])>.01:
            members=points.pop(tuple(b[1:3]))
            for node in members:
                node[2]=a[2]
            points.setdefault(tuple(b[1:3]),[]).extend(members)
    for zone in _items(root,"zone"):
        for key in ("filled_polygon","polygon"):
            for poly in _items(zone,key):
                for point in _items(_get(poly,"pts"),"xy"):
                    move(point)
    # A rotated rectangle cannot be serialized as an axis-aligned gr_rect.
    for rect in list(_items(root,"gr_rect")):
        x,y=_get(rect,"start")[1:3]
        u,v=_get(rect,"end")[1:3]
        vertices=[transform(p,angle) for p in ((x,y),(u,y),(u,v),(x,v))]
        root.remove(rect)
        for start,end in zip(vertices,vertices[1:]+vertices[:1]):
            root.append([sexpdata.Symbol("gr_line"),[sexpdata.Symbol("start"),*start],
                         [sexpdata.Symbol("end"),*end],_get(rect,"layer")])
    folder=Path(folder)
    folder.mkdir(parents=True,exist_ok=True)
    path=folder/"route_frame.kicad_pcb"
    if path.resolve()==board.path.resolve():
        raise ValueError("Use a distinct output folder for route rotation.")
    path.write_text(sexpdata.dumps(root),encoding="utf8")
    return str(path)


def check_geometry(original,rotated,angle):
    """Catch unsupported transforms, shorts and geometry loss before solving."""
    from shapely.affinity import rotate as turn
    import shapely as sh
    if original.copper.keys()!=rotated.copper.keys() or len(original.barrels)!=len(rotated.barrels):
        raise ValueError("Rotation changed the board inventory.")
    for key,source in original.copper.items():
        moved=rotated.copper[key]
        expected=turn(source,-angle,origin=(0,0))
        # Circular features are re-polygonized with the new frame axes.
        if (len(sh.get_parts(source))!=len(sh.get_parts(moved)) or
                expected.symmetric_difference(moved).area>max(1e-8,source.length*.001)):
            raise ValueError(f"Rotation changed copper on {key}. Check geometry in the route frame.")
