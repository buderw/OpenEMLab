"""Small, conservative KiCad copper importer for the sheet DC worker.

Lengths in this module are in mm, except for the final solve_mesh interface.
One fixed coordinate grid (1 nm) keeps coincident boundaries identical.
"""
from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass, field
from hashlib import sha256
import math
from pathlib import Path

import numpy as np
import sexpdata
import shapely as sh
from shapely import affinity

GRID = 1e-6
RHO = 1.724e-8


def _items(node, key):
    return (x for x in node[1:] if isinstance(x, list) and x and str(x[0]) == key)


def _get(node, key, default=()):
    return next(_items(node, key), default)


def _value(node, key, default=None):
    return _get(node, key, [key, default])[1]


def _positive(value, label):
    if (isinstance(value, bool) or not isinstance(value, (int,float))
            or not math.isfinite(value) or value <= 0):
        raise ValueError(f"Missing or invalid {label}")
    return float(value)


def _layer_depths(layers, stack, thickness):
    """Resolve copper midplanes only when the entire dielectric stack is known."""
    indices = [i for i, row in enumerate(stack) if str(row[1]) in layers]
    if [str(stack[i][1]) for i in indices] != layers:
        return {}
    z = {layers[0]: 0.0}
    for i,j in zip(indices,indices[1:]):
        a, b = str(stack[i][1]), str(stack[j][1])
        between = stack[i+1:j]
        if a not in thickness or b not in thickness or not between:
            return {}
        height = 0
        for row in between:
            depths = list(_items(row,'thickness'))
            if len(depths)!=1+sum(str(tok)=='addsublayer' for tok in row[2:]) or _get(row,'add_sublayer'):
                return {}
            height += sum(_positive(d[1],'dielectric thickness') for d in depths)
        z[b] = z[a] + height + (thickness[a]+thickness[b])/2
    return z


def _xy(node, key):
    return tuple(map(float, _get(node, key)[1:3]))


def _arc_geometry(row):
    """Return center and signed angular travel through the KiCad middle point."""
    a,b,c=(complex(*_xy(row,key)) for key in ("start","mid","end"))
    u,v=b-a,c-a
    area=(u.conjugate()*v).imag
    if abs(area)<1e-14:
        raise ValueError("Collinear arc points")
    center=a+0.5j*(abs(v)**2*u-abs(u)**2*v)/area
    radius=abs(a-center)
    direction=1 if area>0 else -1
    z=(c-center)/(a-center)
    theta=direction*((direction*math.atan2(z.imag,z.real))%(2*math.pi))
    return a,c,center,radius,theta


def _arc_track(row,tolerance):
    """Approximate the centerline within the specified sagitta."""
    a,c,center,radius,theta=_arc_geometry(row)
    max_step=4*math.asin(math.sqrt(min(tolerance/(2*radius),.01)))
    count=max(2,math.ceil(abs(theta)/max_step))
    if count>20000:
        raise ValueError("Arc has too many chords. Increase arc_tolerance_mm.")
    points=center+(a-center)*np.exp(1j*np.linspace(0,theta,count+1))
    points[0],points[-1]=a,c
    return sh.LineString(np.column_stack((points.real,points.imag)))


def _reference(fp):
    for entry in _items(fp, 'property'):
        if str(entry[1]) == 'Reference':
            return str(entry[2])
    for entry in _items(fp, 'fp_text'):
        if str(entry[1]) == 'reference':
            return str(entry[2])
    raise ValueError("Footprint has no Reference")


def _place(shape, xy, angle):
    return affinity.translate(affinity.rotate(shape, -angle, origin=(0, 0)), *xy)


def _oval(w, h):
    if w == h:
        return sh.Point(0, 0).buffer(w/2)
    dx, dy = max(0, (w-h)/2), max(0, (h-w)/2)
    return sh.LineString([(-dx, -dy), (dx, dy)]).buffer(min(w,h)/2)


def _pad_shape(pad):
    w, h = _xy(pad, 'size')
    _positive(min(w,h), "pad size")
    kind = str(pad[3])
    if kind in ('oval', 'circle'):
        return _oval(w, h)
    if kind in ('rect', 'roundrect'):
        radius = float(_value(pad, 'roundrect_rratio', 0)) * min(w,h)
        if not 0 <= radius <= min(w,h)/2 or _get(pad, 'chamfer'):
            raise ValueError("Unsupported corner treatment")
        if radius == min(w,h)/2:
            return _oval(w, h)
        corner_x, corner_y = w/2-radius, h/2-radius
        return sh.box(-corner_x, -corner_y, corner_x, corner_y).buffer(radius)
    if kind == "custom":
        anchor = str(_value(_get(pad, "options"), "anchor"))
        if anchor == "rect":
            shapes = [sh.box(-w/2, -h/2, w/2, h/2)]
        elif anchor == "circle" and w == h:
            shapes = [_oval(w, h)]
        else:
            raise ValueError("Unsupported custom pad anchor")
        primitives = _get(pad, "primitives")[1:]
        if not primitives:
            raise ValueError("Missing custom pad primitives")
        for row in primitives:
            pts = _get(row, "pts")[1:]
            if (str(row[0]) != "gr_poly" or str(_value(row, "fill")) != "yes"
                    or _value(row, "width") != 0 or len(pts) < 3
                    or any(str(p[0]) != "xy" or len(p) != 3 for p in pts)):
                raise ValueError("Expected filled, zero-stroke custom pad polygons")
            polygon = sh.Polygon([p[1:] for p in pts])
            if not polygon.is_valid or polygon.area <= 0:
                raise ValueError("Invalid custom pad polygon")
            shapes.append(polygon)
        copper = sh.union_all(shapes)
        if copper.geom_type != "Polygon":
            raise ValueError("Disconnected custom pad copper")
        return copper
    raise ValueError(f"Unsupported pad geometry {kind}")


def _fill(zone, layer):
    shapes = []
    for fill in _items(zone, 'filled_polygon'):
        if str(_value(fill, 'layer', layer)) != layer:
            continue
        pts = _get(fill, 'pts')
        if _get(pts, 'arc'):
            raise ValueError("Unsupported curved zone boundary")
        p = sh.Polygon([xy[1:3] for xy in _items(pts, 'xy')])
        if not p.is_valid:
            # KiCad can encode cutouts by walking a slit in both directions.
            repaired = p.buffer(0)
            if not math.isclose(repaired.area, p.area, abs_tol=1e-10):
                raise ValueError("Invalid filled zone geometry")
            p = repaired
        shapes.append(p)
    if not shapes:
        raise ValueError(f"Missing filled polygon on {layer}. Refill zones and save in KiCad")
    return shapes


@dataclass
class Barrel:
    name: str
    net: str
    layers: list[str]
    bore: sh.Polygon
    drill: float
    center: tuple[float,float]
    # Empty diameter map denotes a footprint pin, whose pad may be noncircular.
    pad_diameters_mm: dict[str,float] = field(default_factory=dict)
    backdrill: dict | None = None
    backdrill_bore: sh.Polygon | None = None
    backdrills: list[dict] = field(default_factory=list)
    backdrill_bores: list[sh.Polygon] = field(default_factory=list)

    def hole_on(self, layer):
        i=self.layers.index(layer)
        for row,bore in zip(self.backdrills,self.backdrill_bores):
            stop=self.layers.index(row["stop_layer"])
            if (i<stop if row["from_layer"]==self.layers[0] else i>stop):
                return bore
        return self.bore

    @property
    def land_layers(self):
        return [l for l in self.layers if self.pad_diameters_mm.get(l, 1.)]

    @property
    def plated_layers(self):
        return [l for l in self.layers if self.hole_on(l) is self.bore]

    def require_all_lands(self, solver):
        if self.backdrill or self.land_layers != self.layers:
            raise ValueError(f"{solver} does not support removed lands or backdrill on {self.name}")


def _flag(node, key):
    row = _get(node, key, (key, 'no'))
    if len(row) != 2 or str(row[1]) not in ('yes','true','no','false'):
        raise ValueError(f"Invalid {key}")
    return str(row[1]) in ('yes','true')


def _diameter(value, drill, name):
    if type(value) in (float,int) and value == 0:
        return 0.
    if _positive(value, f"{name} diameter") <= drill:
        raise ValueError(f"{name} diameter must exceed drill or be zero")
    return float(value)


def _via_sizes(item, layers, via):
    size = _positive(_value(item,'size'),'via size')
    if size <= via.drill:
        raise ValueError("Via size must exceed drill")
    sizes = dict.fromkeys(via.layers, size)
    stack = _get(item, 'padstack')
    if not stack:
        return sizes
    mode = str(_value(stack, 'mode'))
    rows = list(_items(stack, 'layer'))
    if (mode not in ('custom', 'front_inner_back') or not rows or
            len(stack) != len(rows)+2 or len(list(_items(item,'padstack'))) != 1):
        raise ValueError(f"Unsupported via padstack on {via.name}")
    seen = set()
    for row in rows:
        if len(row) != 3 or len(_get(row,'size')) != 2:
            raise ValueError(f"Expected one circular padstack size on {via.name}")
        layer = str(row[1])
        allowed = layers if mode == 'custom' else ('Inner',layers[-1])
        if layer in seen or layer not in allowed:
            raise ValueError(f"Invalid or duplicate padstack layer {layer} on {via.name}")
        seen.add(layer)
        diameter = _diameter(_value(row,'size'), via.drill, via.name)
        # KiCad can serialize all board layers even for a blind via.
        for target in (layers[1:-1] if layer == 'Inner' else [layer]):
            if target in sizes:
                sizes[target] = diameter
    return sizes


def _backdrill(item, override, via, layers, z):
    row = _get(item, 'backdrill')
    if "backdrills" in override:
        rows=override["backdrills"]
        if row or "backdrill" in override or not isinstance(rows,list) or len(rows) not in (1,2):
            raise ValueError(f"Expected one or two exclusive backdrills on {via.name}")
    elif row:
        span = _get(row, 'layers')
        if (len(span) != 3 or len(_get(row,'size')) != 2 or len(row) != 3
                or len(list(_items(item,'backdrill'))) != 1 or 'backdrill' in override):
            raise ValueError(f"Invalid or duplicate backdrill on {via.name}")
        rows = [dict(from_layer=str(span[1]), stop_layer=str(span[2]), diameter_mm=_value(row,'size'))]
    elif 'backdrill' in override:
        rows = [override['backdrill']]
    else:
        return
    via.backdrills=[_drill_spec(data,via,layers,z) for data in rows]
    via.backdrills.sort(key=lambda d: layers.index(d["from_layer"]))
    if len(rows)==2:
        top,bottom=via.backdrills
        if top["from_layer"]==bottom["from_layer"]:
            raise ValueError("Backdrills require distinct entry faces")
        if layers.index(top["stop_layer"])>=layers.index(bottom["stop_layer"]):
            raise ValueError("Overlapping backdrill stops")
    via.backdrill_bores=[sh.Point(via.center).buffer(d["diameter_mm"]/2) for d in via.backdrills]
    # Legacy readers use this field to reject unsupported drilled structures.
    via.backdrill=via.backdrills[0]
    via.backdrill_bore=via.backdrill_bores[0]


def _drill_spec(data,via,layers,z):
    if not isinstance(data, dict) or set(data)-{'from_layer','stop_layer','diameter_mm','stub_mm'}:
        raise ValueError(f"Invalid backdrill on {via.name}")
    start, stop = data.get('from_layer'), data.get('stop_layer')
    if start not in (layers[0],layers[-1]) or start not in via.layers or stop not in via.layers[1:-1]:
        raise ValueError(f"Backdrill requires a board face and interior stop layer on {via.name}")
    diameter = _positive(data.get('diameter_mm'), 'backdrill diameter_mm')
    if diameter <= via.drill:
        raise ValueError("Backdrill diameter must exceed via drill")
    stub = data.get('stub_mm',0.)
    neighbor = via.layers[via.layers.index(stop) + (-1 if start == layers[0] else 1)]
    if (type(stub) not in (int,float) or not math.isfinite(stub) or stub < 0
            or (stop in z and neighbor in z and stub >= abs(z[neighbor]-z[stop]))):
        raise ValueError(f"Invalid backdrill stub_mm on {via.name}")
    return dict(from_layer=start,stop_layer=stop,diameter_mm=diameter,stub_mm=float(stub))


class Board:
    """Parse named nets and resolve physical copper for selected circuits."""

    def __init__(self, spec, *, allow_slots=False):
        self.allow_slots=allow_slots
        self.slot_window=sh.box(*spec['bounds_mm']) if allow_slots else None
        self.path = Path(spec['board'])
        data = self.path.read_bytes()
        self.digest = sha256(data).hexdigest()
        self.root = sexpdata.loads(data.decode('utf-8-sig'), nil=None)
        if str(self.root[0]) != 'kicad_pcb':
            raise ValueError("Expected a KiCad PCB")
        self.net_names = {int(n[1]): str(n[2]) for n in _items(self.root, 'net')
                          if len(n) >= 3 and isinstance(n[1], int)}
        self.layers = [str(n[1]) for n in _get(self.root, 'layers')[1:]
                       if str(n[1]).endswith('.Cu')]
        if not self.layers:
            raise ValueError("Missing copper layers")
        self.stack = list(_items(_get(_get(self.root,'setup'),'stackup'),'layer'))
        self.thickness = {str(l[1]): float(_value(l, 'thickness')) for l in self.stack
                          if str(l[1]) in self.layers and _get(l, 'thickness')}
        self.thickness.update(spec.get('thickness_mm_by_layer', {}))
        self.z = (dict(spec['z_mm_by_layer']) if 'z_mm_by_layer' in spec
                  else _layer_depths(self.layers,self.stack,self.thickness))
        self.pads = {}
        for fp in _items(self.root, 'footprint'):
            for pad in _items(fp, 'pad'):
                if str(pad[2]) == 'np_thru_hole':
                    continue
                name = f"{_reference(fp)}.{pad[1]}"
                self.pads.setdefault(name, []).append((fp, pad))
        self.barrels = []
        self.via_padstacks = spec.get('via_padstacks', {})
        if not isinstance(self.via_padstacks,dict):
            raise ValueError("via_padstacks must map via names to padstack objects")
        self.contacts = {}
        self.copper = {}
        self.holes = defaultdict(list)
        self.unplated = []
        self.arc_tolerance=_positive(spec.get("arc_tolerance_mm",.001),"arc_tolerance_mm")

    def inventory(self):
        """Count routed features before any net filtering or geometry union."""
        counts=defaultdict(lambda:defaultdict(int))
        excluded=defaultdict(int)
        for parent in (self.root,*_items(self.root,"footprint")):
            for item in parent[1:]:
                if not isinstance(item,list) or not item:
                    continue
                kind=str(item[0])
                if kind in ("pad","via","segment","arc","zone"):
                    if kind=="zone" and _get(item,"keepout"):
                        continue
                    if kind=="pad" and str(item[2])=="np_thru_hole":
                        continue
                    net=self.net(item)
                    if net:
                        counts[net][kind]+=1
                    else:
                        excluded["unassigned_"+kind]+=1
                elif (kind.startswith(("gr_","fp_")) or kind in ("property","image","dimension")) and str(_value(item,"layer")).endswith(".Cu"):
                    if any(str(v)=="hide" for v in item[1:]) or str(_value(item,"hide","no"))=="yes":
                        continue
                    excluded[kind]+=1
        return {"named_nets":{k:dict(v) for k,v in counts.items()},"unmodeled":dict(excluded)}

    def net(self, node):
        token = _value(node, 'net', '')
        if isinstance(token, int):
            return self.net_names.get(token, '')
        return str(token)

    def pad_net(self, name):
        entries = self.pads.get(name, [])
        if len(entries) != 1:
            raise ValueError(f"Missing or ambiguous pad {name}")
        net = self.net(entries[0][1])
        if not net:
            raise ValueError(f"Unconnected pad {name}")
        return net

    def _span(self, feature):
        names = list(map(str, _get(feature,'layers')[1:]))
        if '*.Cu' in names:
            return self.layers.copy()
        if len(names) != 2:
            raise ValueError("Expected two copper layers for a via span")
        a, b = sorted(self.layers.index(k) for k in names)
        return self.layers[a:b+1]

    def _pad(self, fp, pad, selected, parts):
        at = _get(fp, 'at')
        pad_at = _get(pad, 'at')
        angle = float(pad_at[3]) if len(pad_at) > 3 else 0.
        center = tuple(_place(sh.Point(*pad_at[1:3]), at[1:3], float(at[3]) if len(at)>3 else 0).coords[0])
        kind = str(pad[2])
        net = self.net(pad)
        if kind == 'np_thru_hole':
            drill = _get(pad,'drill')
            if _get(drill, 'offset'):
                raise ValueError("Unsupported offset NPTH")
            hole = _oval(*drill[2:4]) if str(drill[1]) == 'oval' else _oval(drill[1],drill[1])
            hole=_place(hole,center,angle)
            self.unplated.append(hole)
            for layer in self.layers:
                self.holes[layer].append(hole)
            return
        if net not in selected:
            return
        name = f"{_reference(fp)}.{pad[1]}"
        if (_get(pad,'padstack') or _flag(pad,'remove_unused_layers') or _flag(pad,'start_end_only')
                or _get(pad,'backdrill') or _get(pad,'tertiary_drill')):
            raise ValueError(f"Unsupported nonuniform pad stack {name}")
        shape = _place(_pad_shape(pad),center,angle)
        if kind == 'thru_hole':
            drill = _get(pad,'drill')
            if _get(drill,'offset') or str(drill[1]) == 'oval':
                if not self.allow_slots:
                    raise ValueError(f"Unsupported plated slot or drill offset on {name}")
                if _get(drill,'offset'):
                    # KiCad locates the drill at the pad anchor and offsets copper.
                    local=affinity.translate(_pad_shape(pad),*_xy(drill,'offset'))
                    shape=_place(local,center,angle)
                dims=drill[2:4] if str(drill[1])=='oval' else [drill[1],drill[1]]
                w,h=(_positive(x,'slot size') for x in dims)
                hole=_place(_oval(w,h),center,angle)
                d=min(w,h)
            else:
                d = _positive(drill[1], 'pad drill')
                hole = sh.Point(center).buffer(d/2)
            castellated=str(_value(pad,"property"))=="pad_prop_castellated"
            if castellated and self.allow_slots:
                if self.slot_window.intersects(hole):
                    raise ValueError("Keep castellated drills outside the cutout window.")
                # Preserve the copper extending into the window without
                # replacing an edge slot with a closed barrel.
                for layer in self._span(pad):
                    parts[net,layer].append(shape)
                    self.holes[layer].append(hole)
                return
            if not shape.contains(hole):
                raise ValueError(f"No annular ring at {name}")
            mask=_get(pad,"layers")[1:]
            if self.allow_slots and "*.Cu" not in mask and self.layers[0] in mask and self.layers[-1] in mask:
                span=self.layers.copy()
                lands={layer:(_xy(pad,"size")[0] if layer in mask else 0.) for layer in span}
                if str(pad[3])!="circle":
                    raise ValueError("Explicit through-hole land selection requires circular pads.")
            else:
                span=self._span(pad)
                lands={}
            barrel=Barrel(name,net,span,hole,d,center,lands)
            self.barrels.append(barrel)
            for layer in span:
                if layer in barrel.land_layers:
                    parts[net,layer].append(shape)
                self.holes[layer].append(hole)
        elif kind in ('smd','connect'):
            layers = [str(l) for l in _get(pad,'layers')[1:] if str(l) in self.layers]
            if self.allow_slots and len(layers)>1:
                for layer in layers:
                    parts[net,layer].append(shape)
                return
            if len(layers) != 1:
                raise ValueError(f"Expected one copper layer for {name}")
            key = net,layers[0]
            self.contacts[name] = key, sh.set_precision(shape,GRID)
            parts[key].append(shape)
        else:
            raise ValueError(f"Unsupported pad type {kind}")

    def _via(self, item, name, parts):
        if any(_get(item,k) for k in ('tertiary_drill','front_post_machining','back_post_machining')):
            raise ValueError(f"Unsupported additional drilling on {name}")
        override = self.via_padstacks.get(name,{})
        if not isinstance(override,dict) or set(override)-{'pad_diameters_mm','backdrill','backdrills'}:
            raise ValueError(f"Invalid via_padstacks entry for {name}")
        xy = _xy(item,'at')
        d = _positive(_value(item,'drill'),'via drill')
        point = sh.Point(xy)
        via = Barrel(name,self.net(item),self._span(item),point.buffer(d/2),d,xy)
        sizes = _via_sizes(item,self.layers,via)
        explicit = override.get('pad_diameters_mm',{})
        if not isinstance(explicit,dict) or set(explicit)-set(via.layers):
            raise ValueError(f"Expected pad_diameters_mm keyed by layers within {name} span")
        remove = _flag(item,'remove_unused_layers')
        keep = _flag(item,'keep_end_layers')
        ends_only = _flag(item,'start_end_only')
        if ends_only and remove:
            raise ValueError(f"Conflicting land removal options on {name}")
        forced = set(map(str,_get(item,'zone_layer_connections')[1:]))
        if forced-set(via.layers):
            raise ValueError(f"Invalid zone_layer_connections on {name}")
        _backdrill(item,override,via,self.layers,self.z)
        for layer,size in sizes.items():
            end = layer in (via.layers[0],via.layers[-1])
            if layer in explicit:
                size = _diameter(explicit[layer], d, name)
            elif ends_only and not end:
                size = 0.
            elif remove and size and layer not in forced and not (keep and end):
                land = point.buffer(size/2)
                if not any(land.intersects(p) for p in parts.get((via.net,layer),())):
                    size = 0.
            if layer not in via.plated_layers:
                if layer in explicit and size:
                    raise ValueError(f"Explicit land inside backdrill on {name} at {layer}")
                size = 0.
            via.pad_diameters_mm[layer] = size
        if any(not via.pad_diameters_mm[d['stop_layer']] for d in via.backdrills):
            raise ValueError(f"Backdrill stop layer needs a retained land on {name}")
        return via

    def build(self, selected):
        """Resolve copper geometry once for the selected net names."""
        parts = defaultdict(list)
        for item in _items(self.root,'segment'):
            net = self.net(item)
            if net in selected:
                line = sh.LineString([_xy(item,'start'),_xy(item,'end')])
                w = _positive(_value(item,'width'),'trace width')
                parts[net,str(_value(item,'layer'))].append(line.buffer(w/2))
        for item in _items(self.root,'arc'):
            net=self.net(item)
            if net in selected:
                w=_positive(_value(item,"width"),"arc width")
                line=_arc_track(item,min(self.arc_tolerance,w/20))
                parts[net,str(_value(item,"layer"))].append(line.buffer(w/2))
        for zone in _items(self.root,'zone'):
            net = self.net(zone)
            if net not in selected or _get(zone,'keepout'):
                continue
            layers = list(map(str, _get(zone,'layers')[1:])) or [str(_value(zone,'layer'))]
            for layer in layers:
                if layer not in self.layers:
                    raise ValueError(f"Unsupported zone layer {layer}")
                parts[net,layer].extend(_fill(zone,layer))
        for fp in _items(self.root,'footprint'):
            if any(self.net(zone) in selected for zone in _items(fp,'zone')):
                raise ValueError("Unsupported footprint copper zone")
            for pad in _items(fp,'pad'):
                self._pad(fp,pad,selected,parts)
        # Resolve unused lands against the same non-via artwork for every via.
        vias = []
        unused = set(self.via_padstacks)
        for i,item in enumerate(_items(self.root,'via'),1):
            name = f'via{i}'
            unused.discard(name)
            if self.net(item) not in selected:
                continue
            vias.append(self._via(item,name,parts))
        if unused:
            raise ValueError(f"Unknown via_padstacks entries {unused}")
        self.barrels.extend(vias)
        for via in vias:
            for layer,size in via.pad_diameters_mm.items():
                self.holes[layer].append(via.hole_on(layer))
                if size:
                    parts[via.net,layer].append(sh.Point(via.center).buffer(size/2))
        for via in vias:
            for layer in set(via.plated_layers)-set(via.land_layers):
                if any(via.bore.intersects(p) for (_,l),shapes in parts.items()
                       if l == layer for p in shapes):
                    raise ValueError(f"Copper touches bare barrel on {via.name} at {layer}")
        holes = {layer: sh.union_all(items, grid_size=GRID) for layer,items in self.holes.items()}
        for key,items in parts.items():
            net,layer = key
            if layer not in self.layers:
                raise ValueError(f"Undefined copper layer {layer}")
            poly = sh.union_all(items,grid_size=GRID)
            if layer in holes:
                poly = sh.difference(poly,holes[layer],grid_size=GRID)
            if poly.is_empty:
                raise ValueError(f"No copper remaining for {net} on {layer}")
            for (other_net,other_layer),other in self.copper.items():
                if layer == other_layer and sh.intersects(poly,other):
                    raise ValueError(f"Short between {net} and {other_net} on {layer}")
            self.copper[key] = poly
        if selected != {net for net,_ in self.copper}:
            raise ValueError("Missing selected copper")
        return self


def _triangulate(poly, pitch):
    """Clip to a common Cartesian grid then triangulate each clipped region."""
    xmin, ymin, xmax, ymax = poly.bounds
    nx = max(1, math.ceil((xmax-xmin)/pitch))
    ny = max(1, math.ceil((ymax-ymin)/pitch))
    if nx*ny > 250_000:
        raise ValueError("Requested mesh too dense. Increase mesh_mm or use a cutout")
    x = np.linspace(xmin,xmax,nx+1)
    y = np.linspace(ymin,ymax,ny+1)
    cells = sh.box(x[:-1],y[:-1,None],x[1:],y[1:,None]).ravel()
    sh.prepare(poly)
    cells = cells[sh.intersects(poly,cells)]
    clipped = sh.intersection(cells,poly,grid_size=GRID)
    chunks = sh.constrained_delaunay_triangles(clipped[sh.area(clipped)>0])
    triangles = sh.get_parts(chunks)
    xyz = sh.get_coordinates(triangles).reshape((-1,4,2))[:,:3,:]
    if not len(xyz) or not math.isclose(sh.area(triangles).sum(),poly.area,rel_tol=1e-4,abs_tol=1e-8):
        raise ValueError("Mesh failed copper area check. Try a different mesh_mm")
    return xyz


def _mesh(board, names, pitch):
    nodes, triangles, terminals, sheets = [], [], {}, []
    for key,copper in board.copper.items():
        net,layer = key
        thickness = _positive(board.thickness.get(layer),f"{layer} thickness (mm)")
        electrode = {name:pad for name,(k,pad) in board.contacts.items() if name in names and k==key}
        for via in board.barrels:
            if via.net==net and layer in via.land_layers:
                tag = via.name if layer==via.layers[0] else via.name+'@'+layer
                electrode[tag] = via.bore.boundary
        regions = []
        # Insert pad edges to keep contact boundaries fixed as the grid changes.
        for name,contact in electrode.items():
            if name in board.contacts:
                regions.append(sh.intersection(copper,contact,grid_size=GRID))
        if regions:
            rest = sh.difference(copper,sh.union_all(regions),grid_size=GRID)
            if not rest.is_empty:
                regions.append(rest)
        else:
            regions = [copper]
        pieces = [_triangulate(part,pitch) for region in regions
                  for part in sh.get_parts(region) if part.area > 0]
        xy, indices = np.unique(np.rint(np.concatenate(pieces).reshape(-1,2)/GRID).astype(np.int64),
                                axis=0,return_inverse=True)
        xy_mm = xy * GRID
        first = len(nodes)
        if first+len(xy)>100_000:
            raise ValueError("Mesh exceeds 100000 nodes. Increase mesh_mm or use a cutout")
        points = sh.points(xy_mm)
        for name,contact in electrode.items():
            ids = np.flatnonzero(sh.dwithin(points,contact,2*GRID))
            if not len(ids):
                raise ValueError(f"No copper touches {name}")
            terminals[name] = list(first+ids)
        sheets.append(dict(net=net,layer=layer,thickness_mm=thickness,copper_mm2=copper.area,
                           islands=len(sh.get_parts(copper)),first_node=first,node_count=len(xy),
                           first_triangle=len(triangles),triangle_count=indices.size//3))
        nodes.extend(xy_mm*1e-3)
        triangles.extend((i,j,k,thickness*1e-3) for i,j,k in first+indices.reshape(-1,3))
    return nodes,triangles,terminals,sheets


def _sheet(spec, names):
    board = Board(spec)
    board.build({board.pad_net(name) for name in names})
    rho = _positive(spec.get('rho_ohm_m',RHO),'rho_ohm_m')
    pitch = _positive(spec.get('mesh_mm',0.5),'mesh_mm')
    vias, barrels = [], []
    for barrel in board.barrels:
        lands = barrel.land_layers
        if len(lands)<2:
            raise ValueError("Sheet DC requires at least two retained lands per barrel")
        p = _positive(spec.get('plating_mm'),'plating_mm')
        ring_mm2 = math.pi*p*(barrel.drill+p)
        a = barrel.name if lands[0]==barrel.layers[0] else barrel.name+'@'+lands[0]
        for left,right in zip(lands,lands[1:]):
            if left not in board.z or right not in board.z:
                raise ValueError("Explicit z_mm_by_layer or complete layer stackup required for vias")
            depth = _positive(board.z[right]-board.z[left], 'barrel depth')
            b = barrel.name+'@'+right
            r = rho*depth*1e3/ring_mm2
            tag = barrel.name if len(barrel.layers)==2 else barrel.name+'@'+left+'-'+right
            vias.append((a,b,r,tag))
            barrels.append(dict(name=tag,net=barrel.net,xy_mm=list(barrel.center),
                                drill_mm=barrel.drill,plating_mm=p,depth_mm=depth,
                                layers=[left,right],resistance_ohm=r))
            a = b
    nodes,triangles,terminals,sheets = _mesh(board,names,pitch)
    return board,rho,pitch,vias,barrels,nodes,triangles,terminals,sheets


def solve(spec: dict) -> dict:
    """Extract selected power and return nets and solve a PCB DC study."""
    from .dc import solve_mesh

    names = {entry[key] for entry in [spec['source'], *spec['loads']] for key in ('positive','negative')}
    board,rho,pitch,vias,barrels,nodes,triangles,terminals,sheets = _sheet(spec,names)
    result = solve_mesh(nodes,triangles,vias,terminals,dict(spec,rho_ohm_m=rho))
    result['mesh']['sheets'] = {s['layer']+' '+s['net']:s for s in sheets}
    result['board'] = dict(path=str(board.path),sha256=board.digest,layers=board.layers,
                           mesh_mm=pitch,rho_ohm_m=rho,barrels=barrels)
    return result
