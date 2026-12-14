"""Rectangular package stack to a reusable thermal resistance/capacitance network."""
from pathlib import Path
import csv
import json
import math
import numpy as np
import shapely as sh
from . import heatnet, report
from .board import Board


def _check(obj,keys):
    if not isinstance(obj,dict) or set(obj)-set(keys.split()):
        raise ValueError("Use fields from "+keys)


def _number(value,minimum=1e-12):
    if type(value) not in (int,float) or not minimum<=value<=1e12:
        raise ValueError("Expected a finite physical value.")
    return float(value)


def _pair(values,minimum=1e-12):
    if not isinstance(values,list) or len(values)!=2:
        raise ValueError("Use a pair of coordinates.")
    return [_number(v,minimum) for v in values]


def _edges(values):
    if not isinstance(values,list) or not 2<=len(values)<=65:
        raise ValueError("Use 2..65 ordered grid edges per axis.")
    edges=np.array([_number(v,-1e9) for v in values])
    if np.any(np.diff(edges)<1e-5):
        raise ValueError("Grid edges must increase.")
    return edges


def _material(records,key):
    obj=records[key]
    _check(obj,"k_W_mK density_kg_m3 cp_J_kgK")
    return tuple(_number(obj[k]) for k in ("k_W_mK","density_kg_m3","cp_J_kgK"))


def _foil(spec,item,thickness):
    _check(item,"board metal")
    board=Board(item)
    inv=board.inventory()
    if inv["unmodeled"]:
        raise ValueError("Foil import includes unmodeled copper.")
    board.build(set(inv["named_nets"]))
    if any(board.holes.values()) or board.barrels:
        raise ValueError("Use a planar board without plated or unplated holes.")
    films=[]
    for name in board.layers:
        shape=sh.union_all([geom for (net,key),geom in board.copper.items() if key==name])
        films.append((_number(board.thickness[name]),shape))
    if sum(t for t,_ in films)>thickness+1e-12:
        raise ValueError("Layer thinner than the board foils.")
    return films,_material(spec["materials"],item["metal"])


def _bumps(spec,item,footprint):
    _check(item,"metal origin_mm pitch_mm diameter_mm count")
    x0,y0=_pair(item["origin_mm"],-1e9)
    px,py=_pair(item["pitch_mm"])
    d=_number(item["diameter_mm"])
    counts=item["count"]
    if not isinstance(counts,list) or len(counts)!=2 or any(type(n)!=int or n<1 for n in counts) or math.prod(counts)>4096:
        raise ValueError("Use 1..4096 bump sites in a rectangular array.")
    if any(n>1 and pitch<d for n,pitch in zip(counts,[px,py])):
        raise ValueError("Bumps overlap.")
    sites=[]
    for i,j in np.ndindex(*counts):
        x,y=x0+i*px,y0+j*py
        if not footprint.covers(sh.box(x-d/2,y-d/2,x+d/2,y+d/2)):
            raise ValueError("A bump exceeds the layer footprint.")
        sites.append((x,y,d))
    return sites,_material(spec["materials"],item["metal"])


def extract(spec):
    _check(spec,"x_mm y_mm layers materials wires ambient_C modes dt_s top_h_W_m2K bottom_h_W_m2K")
    x,y=_edges(spec["x_mm"]),_edges(spec["y_mm"])
    layers=spec["layers"]
    if not isinstance(layers,list) or not 1<=len(layers)<=64:
        raise ValueError("Use a nonempty stack of up to 64 layers.")
    top=_number(spec.get("top_h_W_m2K",0),0)
    bottom=_number(spec.get("bottom_h_W_m2K",0),0)
    if not top+bottom:
        raise ValueError("At least one exposed cooling face is required.")
    nodes,tiles,groups,geometry={},{},{},[]
    link_list=[]
    elevation=0.
    for index,layer in enumerate(layers):
        _check(layer,"name material thickness_mm extent foils bumps limit_C")
        label=heatnet._label(layer["name"])
        if label in groups:
            raise ValueError("Layer names must be unique.")
        if "bumps" in layer and "foils" in layer:
            raise ValueError("Use foils and bumps on separate layers.")
        groups[label]=[]
        extent=layer.get("extent",[0,0,len(x)-1,len(y)-1])
        if not isinstance(extent,list) or len(extent)!=4 or any(type(v)!=int for v in extent):
            raise ValueError("Provide four grid edge indices.")
        a,b,c,d=extent
        if not 0<=a<c<len(x) or not 0<=b<d<len(y) or len(nodes)+(c-a)*(d-b)>64:
            raise ValueError("Check extent and 64-cell stack limit.")
        base=_material(spec["materials"],layer["material"])
        blend=base
        films=[]
        sites=[]
        t=_number(layer["thickness_mm"])
        if "foils" in layer:
            films,blend=_foil(spec,layer["foils"],t)
        if "bumps" in layer:
            sites,blend=_bumps(spec,layer["bumps"],sh.box(x[a],y[b],x[c],y[d]))
        inclusion={}
        for sx,sy,diameter in sites:
            i,j=int(np.searchsorted(x,sx)-1),int(np.searchsorted(y,sy)-1)
            if min(sx-x[i],x[i+1]-sx,sy-y[j],y[j+1]-sy)<diameter/2-1e-10:
                raise ValueError("A bump crosses cell edges. Align grid or pitch.")
            inclusion[i,j]=inclusion.get((i,j),0)+math.pi*diameter**2/4
            geometry.append(dict(kind="bump",location=label,x_mm=sx,y_mm=sy,diameter_mm=diameter,length_mm=t,count=1))
        for i in range(a,c):
            for j in range(b,d):
                if index and (index-1,i,j) not in tiles:
                    raise ValueError("Every tile must sit on a tile below.")
                dx,dy=float(x[i+1]-x[i]),float(y[j+1]-y[j])
                area=dx*dy
                vol=area*t*1e-9
                tile=sh.box(x[i],y[j],x[i+1],y[j+1])
                f=inclusion.get((i,j),0)/area+sum(z*tile.intersection(shape).area for z,shape in films)/(t*area)
                if not 0<=f<=1+1e-10:
                    raise ValueError("Invalid metal volume fraction.")
                f=min(f,1.)
                k1,r1,cp1=base
                k2,r2,cp2=blend
                parallel=(1-f)*k1+f*k2
                series=1/((1-f)/k1+f/k2)
                kxy,kz=(series,parallel) if sites else (parallel,series)
                mass=vol*((1-f)*r1+f*r2)
                capacity=vol*((1-f)*r1*cp1+f*r2*cp2)
                name=f"{label}_{i}_{j}"
                nodes[name]=dict(capacity_J_K=capacity)
                if "limit_C" in layer:
                    nodes[name]["limit_C"]=heatnet._temp(layer,"limit_C")
                groups[label].append(name)
                tiles[index,i,j]=dict(name=name,layer=label,x_mm=float((x[i]+x[i+1])/2),y_mm=float((y[j]+y[j+1])/2),
                    z_mm=elevation+t/2,dx_mm=dx,dy_mm=dy,dz_mm=t,metal_fraction=f,kxy_W_mK=kxy,kz_W_mK=kz,mass_g=mass*1e3)
        elevation+=t
    by_name={v["name"]:v for v in tiles.values()}
    for (z,i,j),v in tiles.items():
        name=v["name"]
        t,w,h=v["dz_mm"],v["dx_mm"],v["dy_mm"]
        for other,axis,k,area in [((z,i+1,j),"dx_mm","kxy_W_mK",h*t),((z,i,j+1),"dy_mm","kxy_W_mK",w*t),
                                  ((z+1,i,j),"dz_mm","kz_W_mK",w*h)]:
            if other in tiles:
                u=tiles[other]
                resistance=500*(v[axis]/v[k]+u[axis]/u[k])/area
                link_list.append(dict(a=name,b=u["name"],resistance_K_W=resistance))
        ambient=0.
        for exposed,film in [(not z,bottom),((z+1,i,j) not in tiles,top)]:
            if exposed and film:
                ambient+=w*h*1e-6/(1/film+t*5e-4/v["kz_W_mK"])
        if ambient:
            nodes[name]["ambient_K_W"]=1/ambient
    wire_mass=0.
    for wire in spec.get("wires",[]):
        _check(wire,"a b count diameter_mm length_mm material")
        a,b=wire["a"],wire["b"]
        count=wire.get("count",1)
        length=_number(wire["length_mm"])
        diameter=_number(wire["diameter_mm"])
        if a==b or a not in nodes or b not in nodes or type(count)!=int or not 1<=count<=10000:
            raise ValueError("Use distinct wire terminal cells and a positive wire count.")
        distance=math.sqrt(sum((by_name[a][k]-by_name[b][k])**2 for k in ["x_mm","y_mm","z_mm"]))
        if length<distance:
            raise ValueError("Wire length is shorter than terminal separation.")
        k,rho,cp=_material(spec["materials"],wire["material"])
        area=count*math.pi*diameter**2/4
        mass=rho*area*length*1e-9
        wire_mass+=mass*1000
        for key in [a,b]:
            nodes[key]["capacity_J_K"]+=mass*cp/2
        link_list.append(dict(a=a,b=b,resistance_K_W=1000*length/(k*area)))
        geometry.append(dict(kind="wire",location=a+" to "+b,x_mm="",y_mm="",diameter_mm=diameter,length_mm=length,count=count))
    weights={}
    for label,names in groups.items():
        areas=[by_name[k]["dx_mm"]*by_name[k]["dy_mm"] for k in names]
        weights[label]={k:v/sum(areas) for k,v in zip(names,areas)}
    modes=[]
    for mode in spec["modes"]:
        _check(mode,"name duration_s power_W")
        watts={}
        for label,p in mode.get("power_W",{}).items():
            if label not in weights:
                raise ValueError("Assign power by layer name.")
            watts.update({k:_number(p,0)*weight for k,weight in weights[label].items()})
        modes.append(dict(mode,power_W=watts))
    net=dict(ambient_C=spec["ambient_C"],nodes=nodes,links=link_list,modes=modes)
    if "dt_s" in spec:
        net["dt_s"]=spec["dt_s"]
    return net,weights,list(tiles.values()),geometry,wire_mass


def solve(spec,out=None):
    net,weights,tiles,geometry,wire_mass=extract(spec)
    response=heatnet.solve(net)
    # Unit layer power solves at a common 0 C reference. Area weights also define the monitor.
    calibration=dict(net,ambient_C=0,modes=[dict(name=layer,power_W=w) for layer,w in weights.items()])
    calibration.pop("dt_s",None)
    unit=heatnet.solve(calibration)["modes"]
    def average(values,coeff):
        return sum(values[k]*v for k,v in coeff.items())
    matrix={source:{target:average(row["final_C"],w) for target,w in weights.items()} for source,row in unit.items()}
    result=dict(peak_C=response["peak_C"],peak_node=response["peak_node"],nodes=len(tiles),
                mass_g=wire_mass+sum(tile["mass_g"] for tile in tiles),wire_mass_g=wire_mass,
                bump_count=sum(1 for g in geometry if g["kind"]=="bump"),
                exceeded_limits=response["exceeded_limits"],max_balance_error_W=response["max_balance_error_W"],
                transfer_K_W=matrix,tiles=tiles,modes=response["modes"],layer_order=list(weights),
                warnings=["Rectangular thermal cells with ideal contact, homogenized metal and prescribed films. Unit-power resistances apply only to these boundaries."])
    if out is not None:
        out=Path(out)
        out.mkdir(exist_ok=True,parents=True)
        (out/"heatnet.json").write_text(json.dumps(net,indent=2,allow_nan=False)+"\n",encoding="utf8")
        for filename,records,keys in [("stackup.csv",tiles,list(tiles[0])),
            ("interconnects.csv",geometry,"kind location x_mm y_mm diameter_mm length_mm count".split())]:
            with (out/filename).open("w",newline="",encoding="utf8") as stream:
                writer=csv.DictWriter(stream,fieldnames=keys)
                writer.writeheader()
                writer.writerows(records)
        charts=[]
        if len(weights)>1:
            for name,row in response["modes"].items():
                charts.append(dict(name=name+" final layer temperatures",x=list(range(1,len(weights)+1)),xunit="layer",yunit="deg C",
                    lines={"area mean":[average(row["final_C"],w) for w in weights.values()],
                           "hottest cell":[max(row["final_C"][k] for k in w) for w in weights.values()]}))
        report.render(out/"report.html","Package thermal extraction",result,charts)
    return result
