"""Map internal signal transitions to shared plane contacts."""
from math import isfinite
from .board import _positive
from .route_frame import transform


def configure(config,board,paths,sections,angle):
    if not isinstance(config,dict) or set(config)-{"plane","radius_mm","layer_weights","reference_layers",
            "mesh_mm","stitch","skin_effect"}:
        raise ValueError("Unknown via_coupling setting.")
    radius=_positive(config.get("radius_mm"),"plane contact radius")
    external="plane" in config
    if external:
        if set(config)!={"plane","radius_mm","layer_weights"}:
            raise ValueError("An external plane needs layer_weights and radius_mm.")
        plane=dict(config["plane"])
        if "ports" in plane:
            raise ValueError("Via contacts replace manual plane ports. Omit ports.")
    else:
        refs=config.get("reference_layers")
        if (not isinstance(refs,list) or len(refs)!=2 or any(l not in board.layers for l in refs)
                or abs(board.layers.index(refs[0])-board.layers.index(refs[1]))!=1):
            raise ValueError("Select two adjacent reference_layers for shared return coupling.")
        ref=sections[0]["reference_net"]
        plane={"board":str(board.path),"power":{"net":ref,"layer":refs[0]},
               "return":{"net":ref,"layer":refs[1]},"routed_returns":True,
               "mesh_mm":_positive(config.get("mesh_mm"),"plane mesh_mm"),
               "skin_effect":config.get("skin_effect",False),"shunts":[]}
        for v in board.barrels:
            if v.net!=ref or not set(refs)<=set(v.land_layers):
                continue
            stitch=config.get("stitch")
            if not isinstance(stitch,dict) or set(stitch)!={"r_ohm","l_h","radius_mm"}:
                raise ValueError("Supply stitch r_ohm, l_h and radius_mm for reference vias.")
            plane["shunts"].append(dict(stitch,name="return_"+v.name,xy_mm=list(v.center)))
    weights=config.get("layer_weights",{})
    if not isinstance(weights,dict) or any(l not in board.layers or type(w) not in (int,float)
            or not isfinite(w) or not 0<=w<=1 for l,w in weights.items()):
        raise ValueError("Use signal layer names and return fractions in [0,1].")

    def fraction(layer):
        if layer in weights:
            return weights[layer]
        if external:
            raise ValueError(f"Missing layer_weights for {layer}.")
        i=board.layers.index(layer)
        adjacent=board.layers[max(0,i-1):i]+board.layers[i+1:i+2]
        if len(adjacent)!=1 or adjacent[0] not in refs:
            raise ValueError(f"Specify layer_weights for ambiguous return on {layer}.")
        return float(adjacent[0]==refs[0])

    contacts=[]
    ports={}
    # Group adjacent stacked barrels at a common center before assigning a
    # return fraction. Intermediate lands without routed length cancel.
    for column,(net,path) in enumerate(paths.items()):
        runs=[]
        for step in path["primitives"]:
            if step["kind"]!="via":
                continue
            if runs and runs[-1][-1]["end"]==step["start"]:
                runs[-1].append(step)
            else:
                runs.append([step])
        for run in runs:
            x,y,start=run[0]["start"]
            stop=run[-1]["end"][2]
            signed=fraction(start)-fraction(stop)
            if not signed:
                continue
            candidates=[i for i,s in enumerate(sections) if s["type"]=="cutout"
                        and s["bounds_mm"][0]<x<s["bounds_mm"][2]
                        and s["bounds_mm"][1]<y<s["bounds_mm"][3]]
            if len(candidates)!=1 or len(sections)<2:
                raise ValueError("Each coupled transition needs one window and an interior join.")
            index=candidates[0]
            join=index+1 if index<len(sections)-1 else index
            xy=transform([x,y],-angle) if external else [x,y]
            port=ports.setdefault(tuple(xy),dict(name=run[0]["name"],xy_mm=xy,radius_mm=radius))
            contacts.append(dict(net=net,column=column,join=join,port=port["name"],
                                 vias=[v["name"] for v in run],xy_mm=xy,weight=signed))
    if not contacts:
        raise ValueError("No routed vias change reference weight. Check the plane pair and layer mapping.")
    joins=sorted({c["join"] for c in contacts})
    plane["ports"]=list(ports.values())
    rows={p["name"]:i for i,p in enumerate(plane["ports"])}
    incidence=[[0.]*(len(paths)*len(joins)) for _ in rows]
    for c in contacts:
        col=len(paths)*joins.index(c["join"])+c["column"]
        incidence[rows[c["port"]]][col]+=c["weight"]
    return dict(plane=plane,incidence=incidence,joins=joins),contacts
