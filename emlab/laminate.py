"""Conforming copper, resin and interlayer dielectric thermal domains."""
import math

import numpy as np
import shapely as sh

from .board import GRID, _positive, _value, _xy, _items
from .dc import _integer
from .solid import _mesh
from .solid_view import boundary
from .thermal_maps import patches


def outline(board):
    lines = []
    for item in board.root[1:]:
        if not isinstance(item, list) or not item or str(_value(item,"layer")) != "Edge.Cuts":
            continue
        a,b = _xy(item,"start"),_xy(item,"end")
        if str(item[0]) == "gr_rect":
            lines.append(sh.box(*a,*b).boundary)
        elif str(item[0]) == "gr_line":
            lines.append(sh.LineString([a,b]))
        else:
            raise ValueError("Laminate requires straight Edge.Cuts segments or rectangles.")
    for fp in _items(board.root,"footprint"):
        if any(isinstance(i,list) and i and str(_value(i,"layer"))=="Edge.Cuts" for i in fp[1:]):
            raise ValueError("Footprint Edge.Cuts are unsupported.")
    if not lines:
        raise ValueError("Missing board outline on Edge.Cuts.")
    _, cuts, dangling, invalid = sh.polygonize_full(lines)
    if any(not g.is_empty for g in (cuts,dangling,invalid)):
        raise ValueError("Open or invalid board outline.")
    profile = sh.set_precision(sh.build_area(sh.union_all(lines)),GRID)
    if profile.geom_type != "Polygon" or profile.is_empty or not profile.is_valid:
        raise ValueError("Expected a single closed board outline.")
    return profile


def _sources(board, settings, profile):
    sources = {}
    if not isinstance(settings.get("sources",[]),list):
        raise ValueError("Use a list of component sources.")
    for src in settings.get("sources", []):
        name = src["name"]
        if not isinstance(name,str) or not name.strip() or name in sources:
            raise ValueError("Use unique component names.")
        power = _positive(src["power_W"],"component power_W")
        if "pin" in src:
            if set(src) != {"name","power_W","pin"}:
                raise ValueError("Use either a pin or a surface rectangle.")
            pin = src["pin"]
            if pin not in board.contacts or len(board.pads[pin]) != 1:
                raise ValueError("Source pin must be a unique surface pad.")
            (_,layer),shape = board.contacts[pin]
        else:
            if set(src) != {"name","power_W","side","bounds_mm"} or src["side"] not in ("top","bottom"):
                raise ValueError("Use top or bottom and bounds_mm for a component.")
            layer = board.layers[0 if src["side"]=="top" else -1]
            xy = src["bounds_mm"]
            if (len(xy)!=4 or not all(type(v) in (int,float) and math.isfinite(v) for v in xy)
                    or xy[2]<=xy[0] or xy[3]<=xy[1]):
                raise ValueError("Invalid component bounds_mm.")
            shape = sh.set_precision(sh.box(*xy),GRID)
        if (layer not in (board.layers[0],board.layers[-1]) or not shape.area or
                not profile.covers(shape) or any(shape.intersection(h).area for h in board.holes[layer])):
            raise ValueError(f"Source {name} must lie on intact outer board material.")
        sources[name] = (layer,shape,power)
    for name,side,shape,power in patches(settings,profile,"power_map"):
        layer = board.layers[0 if side=="top" else -1]
        if name in sources or any(shape.intersection(h).area for h in board.holes[layer]):
            raise ValueError(f"Duplicate source or map over drill at {name}.")
        if any(layer==l and shape.intersection(g).area for l,g,_ in sources.values()):
            raise ValueError("Power map overlaps another source.")
        sources[name] = (layer,shape,power)
    return sources


def build(board, pieces, pads, pitch, mode, spec):
    """Mesh dielectric and copper together, then compact copper for the DC solve."""
    settings = spec["thermal"]
    cfg = settings["laminate"]
    if not isinstance(cfg,dict) or set(cfg)-{"resin_W_mK","gaps_W_mK","gap_cells","top_h_W_m2K","bottom_h_W_m2K",
                                             "volumetric_heat_capacity_J_m3K"}:
        raise ValueError("Unsupported laminate settings.")
    if "effective_h_W_m2K" in settings:
        raise ValueError("Replace effective_h_W_m2K with top and bottom laminate films.")
    profile = outline(board)
    layers = board.layers
    gaps = cfg["gaps_W_mK"]
    if len(layers)<2 or not isinstance(gaps,list) or len(gaps)!=len(layers)-1:
        raise ValueError("Supply one gaps_W_mK entry per adjacent copper layer pair.")
    if any(l not in board.z or l not in board.thickness for l in layers):
        raise ValueError("A complete stack is required for laminate heat transfer.")
    if any(not profile.covers(shape) for _,shape in pieces):
        raise ValueError("Copper extends outside board profile.")
    sources = _sources(board,settings,profile)
    cooling = patches(settings,profile,"film_map")
    solids = list(pieces)
    resin = _positive(cfg["resin_W_mK"],"resin conductivity")
    def fill(name,z0,z1,n,k,voids):
        if z1<=z0:
            raise ValueError("Invalid foil or dielectric thickness.")
        occupied = [shape for item,shape in pieces if item["z0_mm"] == z0 and item["z1_mm"] == z1]
        fill_shape = sh.difference(profile,sh.union_all([*occupied,*voids],grid_size=GRID),grid_size=GRID)
        if fill_shape.area:
            solids.append((dict(kind="dielectric",name=name,layer=name,z0_mm=z0,z1_mm=z1,
                                cells=n,conductivity_W_mK=k),fill_shape))

    # The board reader adds every NPTH on every foil, and each via bore only
    # on its plated span. Stacked blind drills can share XY without sharing Z.
    barrels = {v.bore for v in board.barrels}
    through = [hole for hole in board.holes[layers[0]] if hole not in barrels]
    for i,layer in enumerate(layers):
        mid,half = board.z[layer],board.thickness[layer]/2
        fill("Resin "+layer,mid-half,mid+half,_integer(spec.get("thickness_cells",1),"thickness_cells"),
             resin,board.holes[layer])
        if i == len(gaps):
            break
        nxt = layers[i+1]
        z0,z1 = mid+half,board.z[nxt]-board.thickness[nxt]/2
        n = _integer(cfg.get("gap_cells",spec.get("barrel_cells",max(2,math.ceil((z1-z0)/.2)))),"gap_cells")
        for item,_ in pieces:
            if item["kind"]=="barrel" and item["z0_mm"]==z0 and item["cells"]!=n:
                raise ValueError("Match barrel_cells and laminate gap_cells for conforming interfaces.")
        # Remove only drills crossing this interval, including through NPTHs.
        voids = through+[v.bore for v in board.barrels
                         if layer in v.plated_layers and nxt in v.plated_layers]
        fill(layer+" to "+nxt,z0,z1,n,_positive(gaps[i],"gap conductivity"),voids)
    # Insert source edges into the common triangulation without making electrodes.
    constraints = dict(pads)
    for name,(_,shape,_) in sources.items():
        constraints[(name,)] = (None,shape)
    for name,_,shape,_,_ in cooling:
        constraints[("film",name)] = (None,shape)
    xyz,tets,tags,regions,terminals = _mesh(solids,constraints,pitch,mode,layers[-1])
    nc = sum(r["tetrahedra"] for r in regions[:len(pieces)])
    nodes, remap = np.unique(tets[:nc].ravel(),return_inverse=True)
    electrical = (xyz[nodes],remap.reshape(-1,4),tags[:nc],regions[:len(pieces)],
                  {pin:np.searchsorted(nodes,ids) for pin,ids in terminals.items()})
    faces,_ = boundary(tets,np.zeros(len(tets),int))
    film = np.zeros(len(xyz))
    offset = np.zeros(len(xyz))
    loads, areas, zones, footprints = {}, {}, {}, {}
    for side,layer,z in (("top",layers[0],xyz[:,2].min()),("bottom",layers[-1],xyz[:,2].max())):
        surface = faces[np.all(xyz[faces,2]==z,axis=1)]
        polygons = sh.polygons(xyz[surface,:2])
        area = sh.area(polygons)
        expected = profile.difference(sh.union_all(board.holes[layer])).area
        if expected<=0 or abs(area.sum()/expected-1)>1e-4:
            raise ValueError(f"Thermal {side} surface area mismatch.")
        areas[side]=float(area.sum())
        h = cfg.get(side+"_h_W_m2K",0)
        if type(h) not in (float,int) or not math.isfinite(h) or h<0:
            raise ValueError("Surface film coefficients must be nonnegative.")
        centers = sh.centroid(polygons)
        coefficient = np.full(len(area),h,dtype=float)
        delta = np.zeros(len(area))
        for name,target,shape,local,air in cooling:
            if target != side:
                continue
            use = sh.contains(shape,centers)
            actual = float(area[use].sum())
            if not actual:
                raise ValueError(f"No surface for cooling zone {name}.")
            coefficient[use] = local
            delta[use] = air-float(settings["ambient_C"])
            zones[name] = dict(side=side,area_mm2=actual,h_W_m2K=local,air_C=air)
        weights = area*coefficient*1e-6/3
        np.add.at(film,surface,weights[:,None])
        np.add.at(offset,surface,(weights*delta)[:,None])
        for name,(target,shape,power) in sources.items():
            if target != layer:
                continue
            use = sh.contains(shape,centers)
            total = area[use].sum()
            if total<=0 or abs(total/shape.area-1)>1e-4:
                raise ValueError(f"Source footprint coverage failed for {name}.")
            ids,inv = np.unique(surface[use].ravel(),return_inverse=True)
            weights = np.bincount(inv,weights=np.repeat(area[use]/total/3,3))
            loads[name] = (ids,weights,power)
            footprints[name] = dict(side=side,bounds_mm=list(shape.bounds),area_mm2=float(total),
                                    node_count=len(ids))
    return electrical,dict(xyz=xyz,tets=tets,tags=tags,regions=regions,nodes=nodes,nc=nc,
                           film=film,loads=loads,areas=areas,offset=offset,zones=zones,footprints=footprints)
