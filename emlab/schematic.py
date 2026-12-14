'''Declarative board-to-board electrical rule checks on pin-level netlists.'''
from collections import defaultdict
import csv
from html import escape
import json
import math
from pathlib import Path


def _name(value):
    if not isinstance(value,str) or not value.strip() or "." in value:
        raise ValueError("Boards, references and pin IDs need nonempty names without dots")
    return value


def _number(x):
    if type(x) not in (int,float) or not math.isfinite(x):
        raise ValueError("Expected a finite electrical limit")
    return x


def _validate(library):
    for mpn,model in library.items():
        pins=model["pins"]
        if not pins or not isinstance(pins,dict) or not mpn.strip():
            raise ValueError("Specify a part number and pin definitions")
        for name,pin in pins.items():
            _name(name)
            kind=pin["kind"]
            if kind not in {"in","out","source","supply","passive","connector","nc"}:
                raise ValueError(f"Unknown pin function on {mpn}.{name}")
            keys={"out":["vol_max","voh_min","min_V","max_V"],
                  "in":["vil_max","vih_min","min_V","max_V"],
                  "supply":["min_V","max_V"],"source":["voltage_V"]}.get(kind,[])
            if any(k not in pin for k in keys):
                raise ValueError(f"Incomplete electrical limits on {mpn}.{name}")
            if any(_number(pin[k])>_number(pin[l]) for k,l in zip(keys[::2],keys[1::2])):
                raise ValueError("Reversed electrical limits")
            for k in keys:
                _number(pin[k])
            if "optional" in pin and type(pin["optional"])!=bool:
                raise ValueError("Optional must be boolean")
            if "requires" in pin:
                req=pin["requires"]
                if req["mpn"] not in library or len(library[req["mpn"]]["pins"])!=2:
                    raise ValueError("Required part must name a known two-terminal component")
                _number(req["to_V"])
        if "series" in model:
            if (model["series"] not in ("resistor","capacitor","switch") or len(pins)!=2
                    or any(p["kind"]!="passive" for p in pins.values())):
                raise ValueError("Series links require exactly two passive pins")
        if any(_number(x)<=0 for x in model.get("ratings",{}).values()):
            raise ValueError("Ratings must be positive")


def _groups(nets,links):
    '''Partition nets into connected islands.'''
    graph={key:set() for key in nets}
    for a,b in links:
        graph[a].add(b)
        graph[b].add(a)
    labels={}
    for root in sorted(graph):
        if root in labels:
            continue
        todo=[root]
        while todo:
            key=todo.pop()
            if key in labels:
                continue
            labels[key]=root
            todo.extend(graph[key]-labels.keys())
    return labels


def solve(spec,out=None):
    library=spec["library"]
    _validate(library)
    pins={}
    wired={}
    instances={}
    direct=[]
    dc=[]
    ac=[]
    findings=[]
    def issue(code,where,detail):
        findings.append(dict(code=code,pins=list(where),detail=detail))
    for board,parts in spec["boards"].items():
        _name(board)
        if not parts:
            raise ValueError("Empty board")
        for ref,instance in parts.items():
            key=board+"."+_name(ref)
            mpn=instance["mpn"]
            if mpn not in library:
                raise ValueError("Unknown part "+mpn)
            model=library[mpn]
            instances[key]=mpn
            local=[key+"."+name for name in model["pins"]]
            if set(instance["nets"])-set(model["pins"]):
                raise ValueError(f"Undefined pin on {key}")
            symbol=instance.get("symbol")
            if symbol is not None and set(symbol)-set(model["pins"]):
                issue("symbol",local,"Extra symbol pins on "+key)
            for name,pin in model["pins"].items():
                address=key+"."+name
                pins[address]=pin
                net=instance["nets"].get(name)
                if symbol is not None and symbol.get(name)!=pin["kind"]:
                    issue("symbol",[address],f"Symbol differs from {mpn} function {pin['kind']}")
                if net is None:
                    if not pin.get("optional") and pin["kind"]!="nc":
                        issue("unwired",[address],"Mandatory pin is unconnected")
                else:
                    if not isinstance(net,str) or not net.strip():
                        raise ValueError("Use null for a disconnected pin")
                    wired[address]=board+"."+net
                    if pin["kind"]=="nc":
                        issue("reserved",[address],"No-connect pin is wired")
            mode=model.get("series")
            if mode=="switch" and type(instance.get("closed"))!=bool:
                raise ValueError("Specify switch state as closed true or false")
            if mode and all(k in wired for k in local):
                pair=tuple(wired[k] for k in local)
                if mode=="capacitor":
                    ac.append(pair)
                elif mode=="resistor" or instance["closed"]:
                    dc.append(pair)
            ratings=model.get("ratings",{})
            operating=instance.get("operating",{})
            if set(operating)-set(ratings):
                raise ValueError("Unknown operating quantity on "+key)
            fraction=_number(instance.get("derating",1.))
            if not 0<fraction<=1:
                raise ValueError("Derating must be in (0,1]")
            for unit,maximum in ratings.items():
                if unit not in operating:
                    issue("missing_stress",local,"Provide operating value for "+unit)
                elif abs(_number(operating[unit]))>fraction*maximum:
                    issue("derating",local,f"{abs(operating[unit]):g} {unit} exceeds {fraction*maximum:g} {unit}")
    if not instances:
        raise ValueError("Supply populated boards")
    mated=set()
    for pair in spec.get("links",[]):
        if not isinstance(pair,list) or len(pair)!=2 or any(
                p not in pins or pins[p]["kind"]!="connector" for p in pair):
            raise ValueError("Links require two connector pins")
        a,b=pair
        if a.split(".")[0]==b.split(".")[0] or mated.intersection(pair):
            raise ValueError("Mate connector pins once across distinct boards")
        mated.update(pair)
        if a in wired and b in wired:
            direct.append((wired[a],wired[b]))
        else:
            issue("open_link",pair,"Mated connector has an unwired terminal")
    for p in wired:
        if pins[p]["kind"]=="connector" and p not in mated and not pins[p].get("optional"):
            issue("unmated",[p],"Mandatory connector pin has no mate")
    copper=_groups(wired.values(),direct)
    static=_groups(wired.values(),direct+dc)
    extended=_groups(wired.values(),direct+dc+ac)
    domains=defaultdict(list)
    traces=defaultdict(list)
    for p,net in wired.items():
        domains[static[net]].append(p)
        traces[extended[net]].append(p)
    rails={}
    for label,members in domains.items():
        by=defaultdict(list)
        for p in members:
            by[pins[p]["kind"]].append(p)
        drivers=by["out"]+by["source"]
        if len(drivers)>1:
            issue("contention",drivers,"Multiple active drivers on a DC path")
        if len(by["source"])==1 and not by["out"]:
            rails[label]=pins[by["source"][0]]["voltage_V"]
        for p in by["supply"]:
            if label not in rails:
                issue("supply_missing",[p],"No unique DC supply")
            elif not pins[p]["min_V"]<=rails[label]<=pins[p]["max_V"]:
                issue("rail_range",[p,*by["source"]],f"{rails[label]:g} V outside supply range")
        for p in by["out"]:
            if not by["in"]:
                issue("no_receiver",[p],"No receiver reachable at DC")
        for p in by["in"]:
            if not by["out"]:
                issue("no_driver",[p],"No logic driver reachable at DC")
            for q in by["out"]:
                rx,tx=pins[p],pins[q]
                for code,margin in (("low_margin",rx["vil_max"]-tx["vol_max"]),
                                    ("high_margin",tx["voh_min"]-rx["vih_min"]),
                                    ("undervoltage",tx["min_V"]-rx["min_V"]),
                                    ("overvoltage",rx["max_V"]-tx["max_V"])):
                    if margin<0:
                        issue(code,[q,p],f"Voltage margin {margin:.6g} V")
    # A required shunt must be on the local copper and terminate at the named rail voltage.
    for p,net in wired.items():
        req=pins[p].get("requires")
        if not req:
            continue
        found=False
        for key,mpn in instances.items():
            if mpn!=req["mpn"]:
                continue
            a,b=[key+"."+name for name in library[mpn]["pins"]]
            if a in wired and b in wired:
                for i,j in [(a,b),(b,a)]:
                    if (copper[wired[i]]==copper[net] and static[wired[i]]!=static[wired[j]]
                            and rails.get(static[wired[j]])==req["to_V"]):
                        found=True
        if not found:
            issue("required_part",[p],f"Expected {req['mpn']} to {req['to_V']:g} V")
    for bus in spec.get("buses",[]):
        src,dst=bus["drivers"],bus["receivers"]
        if (not isinstance(src,list) or not isinstance(dst,list) or not src or len(src)!=len(dst)
                or len(set(src+dst))!=2*len(src) or any(p not in pins for p in src+dst)):
            raise ValueError("Bus needs equal ordered lists of distinct known pins")
        domain=bus.get("path","dc")
        if domain not in ("dc","extended"):
            raise ValueError("Expected dc or extended path")
        graph=static if domain=="dc" else extended
        seen={}
        for i,(a,b) in enumerate(zip(src,dst)):
            note=f"{bus['name']} position {i}"
            if pins[a]["kind"]!="out" or pins[b]["kind"]!="in":
                issue("direction",[a,b],note+" needs an output and input")
            if a not in wired or b not in wired or graph[wired[a]]!=graph[wired[b]]:
                issue("mapping",[a,b],note+" does not reach its assigned destination")
            if a in wired:
                label=graph[wired[a]]
                if label in seen:
                    issue("bus_short",[seen[label],a],note+" shares another conductor")
                seen[label]=a
    result=dict(board_count=len(spec["boards"]),component_count=len(instances),finding_count=len(findings),
                findings=findings,instances=instances,pin_nets=wired,dc_paths=dict(domains),
                extended_paths=dict(traces),library=library,
                warnings=["Static pin and topology checks. Stress values are supplied. No electrical waveform or current simulation."])
    if out is not None:
        out=Path(out)
        out.mkdir(parents=True,exist_ok=True)
        with (out/"findings.csv").open("w",newline="",encoding="utf8") as stream:
            writer=csv.writer(stream)
            writer.writerow(["code","pin_ids_json","detail_json"])
            for row in findings:
                writer.writerow([row["code"],json.dumps(row["pins"]),json.dumps(row["detail"])])
        _render(result,out/"report.html")
    return result

def _render(result,path):
    wire=result["pin_nets"]
    sections=[]
    index={}
    paths=list(result["extended_paths"].values())
    for key,mpn in result["instances"].items():
        for pin in result["library"][mpn]["pins"]:
            address=key+"."+pin
            if address not in wire:
                paths.append([address])
    for i,members in enumerate(paths):
        items=[]
        for address in sorted(members):
            key,pin=address.rsplit(".",1)
            part=result["instances"][key]
            kind=result["library"][part]["pins"][pin]["kind"]
            index[address]=i
            items.append("<li><b>"+escape(address)+"</b> · "+escape(kind)+" · "+escape(part)+
                         " &nbsp; "+escape(wire.get(address,"Unconnected"))+"</li>")
        sections.append(f'<section id="g{i}"><a href="#checks">Back to checks</a><h3>Path {i+1}</h3><ul>'+
                        "".join(items)+"</ul></section>")
    rows=[]
    for r in result["findings"]:
        links=" ".join(f'<a href="#g{index[p]}">{escape(p)}</a>' for p in r["pins"])
        rows.append("<tr><td>"+escape(r["code"])+"</td><td>"+links+"</td><td>"+escape(r["detail"])+"</td></tr>")
    path.write_text('''<!doctype html><html lang=en><meta charset=utf-8>
<title>OpenEMLab pin checks</title><style>body{max-width:1060px;margin:4vw auto;padding:1em;background:#f0f5fa;
font:15px/1.5 system-ui;color:#122f49}table,section,pre{background:white;padding:1em;border-radius:.8em;margin:1em 0}
td,th{text-align:left;padding:.5em;border-bottom:1px solid #eee}a{color:#04736c;font-weight:bold}
section:target{outline:3px solid #d76b19}ul{border-left:3px solid #026a68;list-style:none;padding:0}
li:before{content:"──● ";color:#026a68}pre{white-space:pre-wrap}</style>
<b>OPENEMLAB / SCHEMATIC VERIFICATION</b><h1 id="checks">'''+str(len(rows))+''' findings</h1>
<p>Select a pin to inspect its extended path. These groups include series capacitors. DC driver checks exclude them.</p>
<table><tr><th>Category</th><th>Pins</th><th>Finding</th></tr>'''+"".join(rows)+'''</table>
<details><summary>Device library and DC paths</summary><pre>'''+escape(json.dumps({
        k:result[k] for k in ("warnings","library","dc_paths")},indent=2))+'''</pre></details>
<h2>Extended paths and disconnected pins</h2>'''+"".join(sections)+"</html>",encoding="utf8")
