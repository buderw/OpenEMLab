"""DC operating points for independent multi-phase distribution networks."""
from itertools import product
from pathlib import Path
import html
import math
import numpy as np
from scipy.optimize import linprog

from . import report


def _number(x, minimum=-math.inf):
    if type(x) not in (int, float) or not math.isfinite(x) or x < minimum:
        raise ValueError("Expected a finite number >= "+str(minimum))
    return float(x)


def _positive(x):
    if _number(x) <= 0:
        raise ValueError("Expected a positive number")
    return float(x)


def _name(x):
    if not isinstance(x,str) or not x.strip() or not x.isprintable() or len(x)>60:
        raise ValueError("Use printable names up to 60 characters")
    return x


def _items(rows, allowed):
    if not isinstance(rows,list) or not rows:
        raise ValueError("Expected a nonempty list")
    for r in rows:
        if not isinstance(r,dict) or set(r)-set(allowed.split())-{"name"}:
            raise ValueError("Unexpected settings. Allowed keys include "+allowed)
    names=[_name(r["name"]) for r in rows]
    if len(set(names))!=len(names):
        raise ValueError("Duplicate name")
    return names


def _resistance(r):
    if "r_ohm" in r:
        if "table_C_ohm" in r or "temperature_C" in r:
            raise ValueError("Choose fixed R or tabulated R at a temperature")
        return _positive(r["r_ohm"])
    t=_number(r["temperature_C"])
    rows=r["table_C_ohm"]
    if len(rows)<2 or any(len(row)!=2 for row in rows):
        raise ValueError("Provide temperature and resistance pairs")
    x=[_number(row[0]) for row in rows]
    y=[_positive(row[1]) for row in rows]
    if not x[0]<=t<=x[-1] or np.any(np.diff(x)<=0):
        raise ValueError("Use increasing temperature samples spanning the operating point")
    return float(np.interp(t,x,y))


def _terminals(pair):
    if not isinstance(pair,list) or len(pair)!=2 or _name(pair[0])==_name(pair[1]):
        raise ValueError("Expected two distinct nodes, positive then negative")
    return pair


def _domain(spec,index):
    branches=spec["branches"]
    regulators=spec["regulators"]
    loads=spec["loads"]
    _items(branches,"nodes r_ohm temperature_C table_C_ohm max_A rating_W kind")
    _items(regulators,"phases set_V droop_ohm sense_candidates")
    _items(loads,"nodes current_A target_V min_V max_V range_A regulator")
    if len(branches)>512 or len(loads)>64 or len(regulators)>32:
        raise ValueError("Reduce domain size")
    nodes={"0"}
    for item in branches+loads:
        nodes.update(_terminals(item["nodes"]))
    senses=[]
    for reg in regulators:
        phases=reg["phases"]
        _items(phases,"nodes weight max_A")
        if len(phases)>32:
            raise ValueError("Too many phases")
        for phase in phases:
            nodes.update(_terminals(phase["nodes"]))
        choices=reg.get("sense_candidates",[phases[0]["nodes"]])
        if not isinstance(choices,list) or not choices:
            raise ValueError("Select at least one sense pair")
        senses.append([_terminals(pair) for pair in choices])
    if math.prod(map(len,senses))>128 or len(nodes)>257:
        raise ValueError("Limit each rail to 128 sense combinations and 256 free nodes")
    names=sorted(nodes-{"0"})
    n=len(names)
    basis=dict(zip(names,np.eye(n)))
    basis["0"]=np.zeros(n)
    def incidence(nodes):
        if not set(nodes)<=basis.keys():
            raise ValueError("Unknown sense node")
        return basis[nodes[0]]-basis[nodes[1]]
    def matrix(rows):
        return np.array([incidence(r["nodes"]) for r in rows])

    b=matrix(branches)
    l=matrix(loads)
    resistance=np.array([_resistance(r) for r in branches])
    conductance=b.T@(b/resistance[:,None])
    limits=[]
    for r,R in zip(branches,resistance):
        if r.get("kind","resistor") not in ("resistor","inductor","bondwire","trace","via"):
            raise ValueError("Unsupported DC branch kind")
        limit=_positive(r["max_A"]) if "max_A" in r else math.inf
        if "rating_W" in r:
            limit=min(limit,math.sqrt(_positive(r["rating_W"])/R))
        limits.append(limit)
    groups=[r["name"] for r in regulators]
    source=[]
    capacity=[]
    fractions=[]
    for r in regulators:
        phases=r["phases"]
        weight=np.array([_positive(p.get("weight",1)) for p in phases])
        weight/=weight.sum()
        fractions.append(weight)
        source.append(weight@matrix(phases))
        capacity.append(min(_positive(p["max_A"])/w if "max_A" in p else math.inf
                            for p,w in zip(phases,weight)))
    setpoint=np.array([_positive(r["set_V"]) for r in regulators])
    droop=np.diag([_number(r.get("droop_ohm",0),0) for r in regulators])
    current=np.array([_number(x["current_A"],0) for x in loads])
    target=np.array([_positive(x["target_V"]) for x in loads])
    bounds=[]
    for r,a in zip(loads,current):
        if r.get("regulator",groups[0] if len(groups)==1 else None) not in groups:
            raise ValueError("Specify the reporting regulator on each load")
        low,high=r.get("range_A",[float(a),float(a)])
        if not _number(low,0)<=a<=_number(high,0):
            raise ValueError("Load range must include nominal current")
        if _number(r.get("min_V",0),0)>_positive(r.get("max_V",1e100)):
            raise ValueError("Inverted voltage limits")
        bounds.append((low,high))

    # One right-hand side for the unloaded bias plus one per independent load.
    rhs=np.block([[np.zeros((n,1)),-l.T],[setpoint[:,None],np.zeros((len(groups),len(loads)))]])
    nominal=np.r_[1.,current]
    best=None
    trials=[]
    for combo in product(*senses):
        sense=np.array([incidence(pair) for pair in combo])
        system=np.block([[conductance,-np.array(source).T],[sense,droop]])
        if np.linalg.cond(system)>1e13:
            trials.append(dict(sense=combo,excluded="singular or poorly conditioned"))
            continue
        solution=np.linalg.solve(system,rhs)
        volt=solution[:n]
        supply=solution[n:]
        flow=b@volt/resistance[:,None]
        load_volts=l@volt
        values=load_volts@nominal
        errors=abs(values/target-1.)
        violation=np.sum((supply@nominal<-1e-9)|(supply@nominal>np.array(capacity)+1e-9))
        violation+=np.sum(abs(flow@nominal)>np.array(limits)+1e-9)
        violation+=sum(v<x.get("min_V",0)-1e-9 or v>x.get("max_V",math.inf)+1e-9
                       for x,v in zip(loads,values))
        score=(int(violation),float(max(errors)),float(sum(errors)))
        trials.append(dict(sense=combo,violations=score[0],max_relative_error=score[1]))
        if best is None or score<best[0]:
            best=score,combo,volt,supply,flow,load_volts
    if best is None:
        raise ValueError("No solvable sense placement. Check ground, connections and controls")
    score,combo,volt,supply,flow,load_volts=best
    volts=volt@nominal
    amps=supply@nominal
    vload=load_volts@nominal
    branch_current=flow@nominal
    out=dict(nodes_V={**dict(zip(names,volts)),"0":0.},sense_trials=trials,
             regulators={},loads={},branches={},violations=score[0])
    # A linear current limit becomes two halfspaces for a bidirectional resistor.
    if any(lo!=hi for lo,hi in bounds):
        constraints=np.vstack((flow,-flow,supply,-supply))
        upper=np.r_[limits,limits,capacity,np.zeros(len(groups))]
        keep=np.isfinite(upper)
        for r,row in zip(loads,load_volts):
            lp=linprog(row[1:],A_ub=constraints[keep,1:],b_ub=(upper-constraints[:,0])[keep],
                       bounds=bounds,method="highs")
            if lp.status==2:
                out["stress"]="No load vector meets current limits"
                break
            if not lp.success:
                raise ValueError("Load optimization failed")
            out.setdefault("worst_case",{})[r["name"]]=dict(min_V=float(row[0]+lp.fun),
                below_min=bool(row[0]+lp.fun<r.get("min_V",0)-1e-9),
                currents_A={x["name"]:float(a) for x,a in zip(loads,lp.x)})
    # Realize the sense equation as a series chain on the master phase.
    spicenodes={s:f"n{index}_{i}" for i,s in enumerate(names)}
    spicenodes["0"]="0"
    def nets(pair):
        return " ".join(spicenodes[x] for x in pair)
    deck=[f"* {index} {spec['name']}"]+[f"* {label} = {node}" for node,label in spicenodes.items()]
    edges=[]
    supplied=0.
    for k,(reg,a,pair,w) in enumerate(zip(regulators,amps,combo,fractions)):
        sense=float(incidence(pair)@volts)
        item=dict(sense=pair,sense_V=sense,total_A=float(a),phases={},
                  over_limit=bool(a>capacity[k]+1e-9 or a < -1e-9))
        out["regulators"][reg["name"]]=item
        for j,(phase,ratio) in enumerate(zip(reg["phases"],w)):
            v=float(incidence(phase["nodes"])@volts)
            i=float(a*ratio)
            supplied+=v*i
            item["phases"][phase["name"]]=dict(output_V=v,current_A=i,power_W=v*i,
                                               output_to_sense_V=v-sense)
            tag=f"{index}_{k}"
            if j==0:
                pos,neg=nets(phase["nodes"]).split()
                deck.extend([f"Vref{tag} a{tag} {neg} DC {setpoint[k]:.17g}",
                             f"Eout{tag} b{tag} a{tag} {pos} {neg} 1",
                             f"Esense{tag} c{tag} b{tag} {nets(pair)} -1",
                             f"Hdrop{tag} {pos} c{tag} Vref{tag} {droop[k,k]/w[0]:.17g}"])
            else:
                deck.append(f"Fshare{tag}_{j} {nets(phase['nodes'])} Vref{tag} {ratio/w[0]:.17g}")
            edges.append((phase["nodes"][::-1],reg["name"]+"."+phase["name"],i,"#04615d"))
    for k,(r,a,R,limit) in enumerate(zip(branches,branch_current,resistance,limits)):
        out["branches"][r["name"]]=dict(kind=r.get("kind","resistor"),current_A=float(a),
            drop_V=float(a*R),r_ohm=float(R),power_W=float(a*a*R),
            limit_A=float(limit) if np.isfinite(limit) else None,over_limit=bool(abs(a)>limit+1e-9))
        deck.append(f"R{index}_{k} {nets(r['nodes'])} {R:.17g}")
        edges.append((r["nodes"],r["name"],a,"#375b91"))
    for k,(load,v,i) in enumerate(zip(loads,vload,current)):
        reg=load.get("regulator",groups[0])
        sense=out["regulators"][reg]["sense_V"]
        out["loads"][load["name"]]=dict(voltage_V=float(v),current_A=float(i),power_W=float(v*i),
            sense_to_load_V=float(sense-v),regulator=reg,
            outside_limits=bool(v<load.get("min_V",0)-1e-9 or v>load.get("max_V",math.inf)+1e-9))
        edges.append((load["nodes"],load["name"],i,"#a5481d"))
        deck.append(f"Iload{index}_{k} {nets(load['nodes'])} DC {i:.17g}")
    loss=float((branch_current**2)@resistance)
    drawn=float(current@vload)
    residual=float(max(abs(b.T@branch_current+l.T@current-np.array(source).T@amps)))
    out.update(total_loss_W=loss,source_W=supplied,load_W=drawn,
               power_residual_W=supplied-loss-drawn,max_kcl_error_A=residual)
    return out,deck,edges


def _svg(diagrams):
    """Directed branch table with repeated node names representing connections."""
    elements=[]
    y=22
    def label(x,y,text,color="#18324b",size=14):
        elements.append(f'<text x="{x}" y="{y}" fill="{color}" font-size="{size}">{html.escape(text)}</text>')
    for rail,edges in diagrams:
        label(12,y,rail+" / conventional DC current",size=17)
        y+=30
        for pair,name,i,color in edges:
            start,end=pair if i>=0 else pair[::-1]
            elements.append(f'<rect x="4" y="{y-18}" width="1000" height="27" fill="#eff5fa"/>')
            label(14,y,start[:24],color)
            label(770,y,end[:24],color)
            label(264,y,name[:36],color)
            label(602,y,f"{abs(i):.5g} A",color)
            for x in (220,720):
                elements.append(f'<path d="M{x} {y-4}h32m-8 -5l8 5 -8 5" stroke="{color}" fill="none"/>')
            y+=31
        y+=17
    return (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1010 {y}" font-family="monospace">'
            +"".join(elements)+"</svg>")


def solve(spec,out=None):
    domains=spec["rails"]
    _items(domains,"branches regulators loads")
    if len(domains)>32:
        raise ValueError("Use at most 32 domains")
    results={}
    deck=["OpenEMLab independent DC distribution networks"]
    diagrams=[]
    warnings=["Ideal DC controllers and fixed loads. Ratings are checked without clipping. Inspect current direction and phase compliance."]
    for i,d in enumerate(domains):
        name=d["name"]
        result,circuit,edges=_domain(d,i)
        results[name]=result
        deck.extend(circuit)
        diagrams.append((name,edges))
        if "stress" in result:
            warnings.append(name+" / "+result["stress"])
        for device,stress in result.get("worst_case",{}).items():
            if stress["below_min"]:
                warnings.append(f"{name} / {device} falls below its voltage limit at {stress['min_V']:.6g} V under load stress.")
    summary=dict(rails=results,total_loss_W=sum(x["total_loss_W"] for x in results.values()),
                 violations=sum(x["violations"] for x in results.values()),
                 min_load_V=min(v["voltage_V"] for x in results.values() for v in x["loads"].values()),
                 warnings=warnings,assumptions=spec)
    if out is not None:
        out=Path(out)
        out.mkdir(exist_ok=True,parents=True)
        (out/"rails.cir").write_text("\n".join(deck+[".op",".end",""]),encoding="utf8")
        svg=_svg(diagrams)
        (out/"tree.svg").write_text(svg,encoding="utf8")
        path=out/"report.html"
        report.render(path,"DC power distribution",summary,[])
        content=path.read_text(encoding="utf8").replace("<main></main>",
            '<section><h3>Power paths</h3>Matching node labels connect within a rail. '
            'Green supplies, blue passives, orange loads. Names shortened for display.'+svg+'</section>')
        path.write_text(content,encoding="utf8")
    return summary
