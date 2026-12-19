"""Multiport power assembly. Each plane port measures local power relative to return."""
import csv
import numpy as np
from . import planes, pdn, report
from .dc import _positive


def schematic(branches,currents,hz):
    """One row per equivalent branch. Repeated port labels are common nodes."""
    from html import escape
    width=1040
    height=90+96*len(branches)
    parts=[f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width} {height}" font-family="monospace" font-size="14">',
           '<rect width="100%" height="100%" fill="#f5fafb"/>',
           f'<text x="24" y="28" font-size="18">Loop connections at {hz/1e6:.4g} MHz</text>',
           '<text x="24" y="54">Identical labels connect. Each current magnitude is for a 1 A drive.</text>']
    for i,(item,current) in enumerate(zip(branches,currents)):
        y=115+96*i
        r,l,inv=pdn._coefficients(item)
        parts.append(f'<g transform="translate(0 {y})" fill="#13374a">')
        for x,key in [(12,"from"),(752,"to")]:
            label=escape(item.get(key,"reference"))
            parts.append(f'<rect x="{x}" y="-17" rx="5" width="208" height="34" fill="#dbebee"/>')
            parts.append(f'<text x="{x+104}" y="5" text-anchor="middle"><title>{label}</title>{label[:22] if len(label)<=22 else "see title"}</text>')
        parts.append(f'<text x="235" y="-25">{escape(item["name"])}   {abs(current):.4g} A</text>')
        parts.append('<g stroke="#036d72" fill="none" stroke-width="2"><path d="M220 0H280 M364 0H450 M534 0H620 M704 0H752"/>')
        symbols=["M0 0h10l8 -10 12 20 12 -20 12 20 12 -20 8 10h10",
                 "M0 0h2"+" a10 10 0 0 1 20 0"*4+"h2",
                 "M0 0H37 M37 -14V14 M47 -14V14 M47 0H84"]
        labels=[]
        for x,value,unit,symbol in zip([280,450,620],[r,l,1/inv if inv else 0],["ohm","H","F"],symbols):
            path=symbol if value else "M0 0H84"
            parts.append(f'<path transform="translate({x} 0)" d="{path}"/>')
            if value:
                labels.append(f'<text x="{x+42}" y="32" text-anchor="middle">{value:.4g} {unit}</text>')
        parts.extend(["</g>",*labels,"</g>"])
    return "".join(parts)+"</svg>"


def connect(z,b,links):
    """Eliminate branch currents using the open-circuit terminal Z matrices."""
    a = b.T@z@b
    i = np.arange(b.shape[1])
    a[:,i,i] += links
    try:
        flow = np.linalg.solve(a,b.T@z)
    except np.linalg.LinAlgError as exc:
        raise ValueError("Singular attachment network") from exc
    return z-z@b@flow,flow


def solve(spec,out=None):
    grid = {k:spec[k] for k in ("start_hz","stop_hz","points")}
    names, blocks, details, warnings = [],[],{},set()
    if not 1<=len(spec["blocks"])<=6:
        raise ValueError("Use one to six power blocks")
    for block in spec["blocks"]:
        name = block["name"]
        if not name or "." in name or name in details:
            raise ValueError("Unique block names without periods required")
        study = dict(block["model"],**grid)
        if block["kind"]=="planes":
            f,z,info = planes.solve(study,return_z=True)
            warnings.update(info["warnings"])
        elif block["kind"]=="pdn":
            f,z,info = pdn.sweep(study)
        else:
            raise ValueError("Choose planes or pdn for each block")
        names.extend(name+"."+port["name"] for port in study["ports"])
        blocks.append(z)
        details[name] = info
    m = len(names)
    links = spec["links"]
    if not 1<=len(links)<=32 or m>40 or len(set(names))!=m or len(f)>1001:
        raise ValueError("Use 1..32 links, <=40 unique terminals and <=1001 frequencies")
    full = np.zeros((len(f),m,m),complex)
    start = 0
    for z in blocks:
        stop = start+z.shape[1]
        full[:,start:stop,start:stop] = z
        start = stop
    jw = 2j*np.pi*f
    def evaluate(branches):
        b = np.zeros((m,len(branches)))
        impedance,labels = [],[]
        for j,link in enumerate(branches):
            if link["name"] in labels or link["from"]==link.get("to"):
                raise ValueError("Provide unique links between distinct endpoints")
            labels.append(link["name"])
            b[names.index(link["from"]),j] = 1
            if link.get("to","reference")!="reference":
                b[names.index(link["to"]),j] = -1
            r,l,ic = pdn._coefficients(dict(link,to=link.get("to","reference")))
            impedance.append(r+jw*l+ic/jw)
        zlink = np.column_stack(impedance)
        loaded,flow = connect(full,b,zlink)
        if not np.isfinite(loaded).all():
            raise ValueError("Nonfinite assembled Z parameters")
        residual = np.max(abs(b.T@loaded-zlink[:,:,None]*flow))
        return f,loaded,(flow,labels,residual)

    drive = names.index(spec["drive"])
    target = _positive(spec["target_ohm"],"impedance target")
    base = evaluate(links)
    search = None
    winner = base
    if "decap_search" in spec:
        ports = [dict(name=x) for x in names]
        ports[drive]["target_ohm"] = target
        cfg = dict(ports=ports,branches=links,decap_search=spec["decap_search"])
        winner,search,trials = pdn._decaps(cfg,base,terminal_nodes=set(names)|{"reference"},evaluate=evaluate)
        if out:
            with (out/"populations.csv").open("w",newline="") as stream:
                w=csv.writer(stream)
                w.writerow(["cost_cents","count","ratio","passed","worst_Hz","port","population"])
                w.writerows(trials)
    _,loaded,(flow,labels,residual) = winner
    mag = abs(loaded[:,drive,drive])
    peak = int(mag.argmax())
    result = dict(headline=f"{1000*mag[peak]:.3f} mOhm peak at {names[drive]}",
                  peak_ohm=float(mag[peak]),peak_Hz=float(f[peak]),target_ohm=target,
                  sampled_pass=bool(mag.max()<=target),max_link_residual_V=float(residual),
                  reciprocity_error_ohm=float(abs(loaded-loaded.transpose(0,2,1)).max()),
                  blocks=details,port_order=names,link_order=labels,
                  warnings=sorted(warnings)+["Differential loop links include supply and return. No inter-block field coupling."])
    if search:
        result["decap_search"] = search
        if not search["sampled_pass"]:
            result["warnings"].append("No population meets every sampled limit. Showing lowest peak ratio.")
    if out:
        drawn=links+([c["branch"] for c in search["selected"]] if search else [])
        svg=schematic(drawn,flow[peak,:,drive],f[peak])
        (out/"connections.svg").write_text(svg,encoding="utf8")
        with (out/"sweep.csv").open("w",newline="") as stream:
            w=csv.writer(stream)
            w.writerow(["frequency_Hz"]+[f"Z{i+1}_{j+1}_{part}_ohm" for i in range(m) for j in range(m)
                                        for part in ("real","imag")])
            for hz,row in zip(f,loaded):
                w.writerow([hz]+[v for x in row.flat for v in (x.real,x.imag)])
        report.render(out/"report.html","Board, package and die impedance",result,[
            dict(name="Driving impedance",x=f,xunit="Hz",yunit="ohm",xlog=True,
                 lines={"Loaded":mag,"Baseline":abs(base[1][:,drive,drive]),"Open block":abs(full[:,drive,drive]),"Target":np.full_like(f,target)}),
            dict(name="Transfer from "+names[drive],x=f,xunit="Hz",yunit="ohm",xlog=True,
                 lines={name:abs(loaded[:,i,drive]) for i,name in enumerate(names)}),
            dict(name="Link current per ampere",x=f,xunit="Hz",yunit="A/A",xlog=True,
                 lines={name:abs(flow[:,i,drive]) for i,name in enumerate(labels)})])
        page=out/"report.html"
        page.write_text(page.read_text(encoding="utf8").replace("<main></main>",svg+"<main></main>"),encoding="utf8")
    return result
