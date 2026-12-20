"""Joint single-ended and differential point-to-point bus extraction."""
import csv
import re

import numpy as np

from . import bankio, bundle, cutout, pair, report


def conductors(spec):
    groups = spec.get("signals")
    if not isinstance(groups,list) or not groups or any(
            not isinstance(g,list) or len(g) not in (1,2) for g in groups):
        raise ValueError("Use signals with one net per single or [P,N] per pair.")
    nets = sum(groups, [])
    if (not 2 <= len(nets) <= 256 or any(not isinstance(n,str) or
            not re.fullmatch(r"[A-Za-z0-9_/][A-Za-z0-9_./+#:-]*",n) for n in nets)
            or len(set(nets)) != len(nets)):
        raise ValueError("Supply 2 to 256 unique ASCII net names.")
    return nets


def _section(item, groups, nets, f, z):
    if not isinstance(item,dict):
        raise ValueError("Each bus section must be an object.")
    data = dict(item)
    kind = data.pop("type",None)
    if kind=="touchstone":
        if set(data)!={"file","order"} or not isinstance(data["order"],list) or len(data["order"])!=2*len(nets):
            raise ValueError("Supply file and order for every near and far conductor.")
        _,s,info = bankio.read(data,f,z,bus=True)
        return s,dict(type=kind,**info),info["notices"]
    if set(data) & {"lanes","nets","frequency_hz","points","start_hz","stop_hz","z0_ohm"}:
        raise ValueError("Set signals, frequency and reference impedance at bus level.")
    data.update(frequency_hz=f.tolist(),z0_ohm=z)
    if kind=="bundle":
        if "backend" in data:
            raise ValueError("Set backend only on 3D cutout sections.")
        r = bundle.solve(data,groups=groups)
        info = dict(type=kind,nodes=r["mesh"]["nodes"],impedance_diff_ohm=r["impedance_diff_ohm"])
    elif kind=="cutout":
        r = cutout.solve(dict(data,nets=nets),bus=True)
        info = dict(type=kind,free_edges=r["mesh"]["free_edges"],acceleration=r["acceleration"],
                    max_relative_residual=r["max_relative_residual"],adaptive_sweep=r["adaptive_sweep"])
    else:
        raise ValueError("Choose bundle, cutout or touchstone for each bus section.")
    return np.array(r["s_real"])+1j*np.array(r["s_imag"]),info,r["warnings"]


def _db(a):
    return 20*np.log10(np.maximum(abs(a),1e-15))


def solve(spec,out):
    nets = conductors(spec)
    groups = spec["signals"]
    n = len(nets)
    f = pair._frequencies(spec)
    z = bankio._reference(spec.get("z0_ohm",50))
    if len(f)<2 or len(f)*(2*n)**2>5_000_000:
        raise ValueError("Use at least two frequencies and at most five million network entries.")
    if not isinstance(spec.get("sections"),list) or not spec["sections"]:
        raise ValueError("Supply bus sections in near-to-far order.")
    chain = None
    sections, warnings = [], []
    for item in spec["sections"]:
        s,info,notes = _section(item,groups,nets,f,z)
        chain = s if chain is None else bankio.cascade(chain,s,bus=True)
        sections.append(info)
        warnings.extend(notes)
    # Power-normalized single or differential drive. All other modes matched.
    t = np.zeros((len(groups),n))
    common = np.zeros_like(t)
    labels = []
    port_rows = []
    j = 0
    for i,g in enumerate(groups):
        labels.append(" | ".join(g))
        t[i,j] = 1
        if len(g)==2:
            t[i,j:j+2] = np.array([1,-1])/np.sqrt(2)
            common[i,j:j+2] = 1/np.sqrt(2)
        for pin,net in zip(("P","N") if len(g)==2 else ("SE",),g):
            port_rows.append((net,pin,j+1,n+j+1))
            j += 1
    charts = []
    peaks = {}
    with (out/"sweep.csv").open("w",newline="") as stream:
        w = csv.writer(stream)
        w.writerow(["source_end","signal","frequency_Hz","S_through_dB","S_return_dB",
                    "group_delay_ps","PSNEXT_dB","PSFEXT_dB","SCD_through_dB"])
        for end,a,b in (("near",slice(0,n),slice(n,None)),("far",slice(n,None),slice(0,n))):
            reflected = t @ chain[:,a,a] @ t.T
            through = t @ chain[:,b,a] @ t.T
            curves = {key:{} for key in ("Transmission","Reflection","Group delay","PSNEXT","PSFEXT","Differential to common")}
            for i,label in enumerate(labels):
                h = through[:,i,i]
                delay = -np.gradient(np.unwrap(np.angle(h)),f)*1e12/(2*np.pi)
                curves["Transmission"][label] = _db(h)
                curves["Reflection"][label] = _db(reflected[:,i,i])
                curves["Group delay"][label] = delay
                other = np.arange(len(groups))!=i
                if other.any():
                    for key,m in (("PSNEXT",reflected),("PSFEXT",through)):
                        curves[key][label] = _db(np.linalg.norm(m[:,i,other],axis=1))
                if len(groups[i])==2:
                    curves["Differential to common"][label] = _db(common[i] @ chain[:,b,a] @ t[i])
                w.writerows((end,label,*row) for row in zip(f,*(v.get(label,[None]*len(f)) for v in curves.values())))
            for key,lines in curves.items():
                if lines:
                    charts.append(dict(name=f"{end.capitalize()} drive · {key}",x=f/1e9,xunit="GHz",
                                       yunit="ps" if key=="Group delay" else "dB",lines=lines))
                    if key in ("PSNEXT","PSFEXT"):
                        peaks[end+"_"+key+"_dB"] = float(max(max(y) for y in lines.values()))
    with (out/"ports.csv").open("w",newline="") as stream:
        w = csv.writer(stream)
        w.writerow(["net","role","near","far"])
        w.writerows(port_rows)
    file = f"bus.s{2*n}p"
    bankio.write(out/file,f,chain,z,names=[end+"_"+net for end in ("near","far") for net in nets])
    warnings.append("Matched point-to-point ports. Check phase sampling before using delay, especially at transmission nulls.")
    result = dict(port_count=2*n,signals=groups,points=len(f),z0_ohm=z,channel_file=file,
                  sections=sections,warnings=list(dict.fromkeys(warnings)),**peaks)
    report.render(out/"report.html","Mixed bus extraction",result,charts)
    return result
