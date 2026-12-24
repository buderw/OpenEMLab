"""Coupled differential lanes. Canonical port order is near P/N by lane, then far P/N."""
import csv
import hashlib
import json
from pathlib import Path
import numpy as np
from . import network,report
from .pair import _frequencies


def _mapped(item,lanes=8):
    order=item.get("order")
    if not isinstance(order,list) or len(order)!=4*lanes or any(type(v)!=int or v<1 for v in order) or len(set(order))!=4*lanes:
        raise ValueError(f"Specify {4*lanes} unique one-based port indices, near P/N by lane then far P/N.")
    return dict(file=item["file"],order=order)


def _demo(f,z,lanes=8):
    count=2*lanes
    if len(f)*(2*count)**2>5_000_000:
        raise ValueError("Reduce lanes or frequency samples in the demo connector.")
    # Synthetic reciprocal discontinuity. Two banks of matched delays separated
    # by a positive capacitance network. This has no vendor connector dimensions.
    cap=np.diag(np.linspace(.040,.065,count))
    for i in range(count-1):
        v=np.eye(count)[i]-np.eye(count)[i+1]
        cap+=(.029 if i%2==0 else .007)*np.outer(v,v)
    y=2j*np.pi*f[:,None,None]*1e-12*z*cap
    t=np.linalg.inv(np.eye(count)+.5*y)
    r=t-np.eye(count)
    s=np.concatenate((np.concatenate((r,t),axis=2),np.concatenate((t,r),axis=2)),axis=1)
    delays=np.tile(15+np.linspace(0,2,count),2)
    phase=np.exp(-2j*np.pi*f[:,None]*1e-12*delays)
    return s*phase[:,:,None]*phase[:,None,:]


def modes(s):
    # Pairwise sum and difference on each axis, ordered near D, far D, near C, far C.
    rows=np.concatenate((s[:,::2]-s[:,1::2],s[:,::2]+s[:,1::2]),axis=1)
    return np.concatenate((rows[:,:,::2]-rows[:,:,1::2],rows[:,:,::2]+rows[:,:,1::2]),axis=2)*.5


def quantities(f,m):
    n=m.shape[1]//4
    idx=np.arange(n)
    thru=m[:,idx+n,idx]
    phase=np.unwrap(np.angle(thru),axis=0)
    curves={"IL_dB":-network.db(thru),"RL_near_dB":-network.db(m[:,idx,idx]),
            "RL_far_dB":-network.db(m[:,idx+n,idx+n]),
            "Scd21_dB":network.db(m[:,idx+3*n,idx]),
            "delay_ps":-np.gradient(phase,f,axis=0)/(2*np.pi)*1e12,
            "phase_deg":np.rad2deg(phase)}
    # Each row is one victim. Sum powers over other uncorrelated aggressors.
    if n==1:
        return curves
    for end,label in ((0,"NEXT"),(n,"FEXT")):
        coupling=abs(m[:,end:end+n,:n]).copy()
        coupling[:,idx,idx]=0
        curves[label+"_dB"]=network.db(coupling.max(axis=2))
        curves["PS"+label+"_dB"]=network.db(np.linalg.norm(coupling,axis=2))
    return curves


def diagnostics(s):
    return dict(max_singular_value=float(np.linalg.svd(s,compute_uv=False).max()),
                reciprocity_error=float(abs(s-s.transpose(0,2,1)).max()))


def compare(model,reference):
    n=model.shape[1]//4
    idx=np.arange(n)
    a,b=model[:,idx+n,idx],reference[:,idx+n,idx]
    error=abs(model-reference)
    return dict(delta_IL_dB=network.db(b)-network.db(a),
                delta_RL_near_dB=network.db(reference[:,idx,idx])-network.db(model[:,idx,idx]),
                delta_RL_far_dB=network.db(reference[:,idx+n,idx+n])-network.db(model[:,idx+n,idx+n]),
                phase_error_deg=np.angle(a*b.conj(),deg=True),
                complex_Sdd21_error=error[:,idx+n,idx],
                complex_Sdd11_error=error[:,idx,idx],
                complex_Sdd22_error=error[:,idx+n,idx+n],
                max_diff_output_error=error[:,:2*n,:n].max(axis=1))


def _chart(f,name,unit,lines):
    return dict(name=name,x=f/1e9,xunit="GHz",yunit=unit,lines=lines)


def _table(path,labels,f,values):
    with path.open("w",newline="",encoding="utf8") as stream:
        w=csv.writer(stream)
        w.writerow(["lane","frequency_Hz",*values])
        for i,label in enumerate(labels):
            w.writerows((label,hz,*[a[k,i] for a in values.values()]) for k,hz in enumerate(f))


def _connector_summary(f,m,labels,path,ref=None):
    with path.open("w",newline="",encoding="utf8") as stream:
        w=csv.writer(stream)
        header=["frequency_Hz","driven_lane","observed_lane","near_Sdd_real","near_Sdd_imag",
                "far_Sdd_real","far_Sdd_imag","NEXT_dB","FEXT_dB"]
        if ref is not None:
            header+=["ref_NEXT_dB","ref_FEXT_dB","delta_NEXT_dB","delta_FEXT_dB",
                     "complex_NEXT_error","complex_FEXT_error"]
        w.writerow(header)
        for src,a in enumerate(labels):
            for dst,b in enumerate(labels):
                if src==dst:
                    continue
                x,y=m[:,dst,src],m[:,dst+len(labels),src]
                near,far=network.db(x),network.db(y)
                columns=[f,[a]*len(f),[b]*len(f),x.real,x.imag,y.real,y.imag,near,far]
                if ref is not None:
                    r,t=ref[:,dst,src],ref[:,dst+len(labels),src]
                    columns.extend([network.db(r),network.db(t),near-network.db(r),far-network.db(t),abs(x-r),abs(y-t)])
                w.writerows(zip(*columns))


def _section(item,f,z,out=None,lanes=8):
    from . import bankio
    data=dict(item)
    kind=data.pop("type")
    name=data.pop("name",kind)
    if kind=="touchstone":
        if set(data)-{"file","order"}:
            raise ValueError("Touchstone sections take file and order only.")
        hz,s,info=bankio.read(_mapped(data,lanes),f,z)
    elif kind=="cutout":
        from . import cutout
        pairs=data.pop("nets")
        if len(pairs)!=lanes or any(not isinstance(a,list) or len(a)!=2 for a in pairs):
            raise ValueError(f"Use {lanes} [P,N] pairs in a full-wave section.")
        if f is None or set(data)&{"start_hz","stop_hz","points","frequency_hz","z0_ohm"}:
            raise ValueError("Provide positive frequencies at channel level for a 3D cutout.")
        data.update(nets=[v for pair in pairs for v in pair],frequency_hz=f.tolist(),z0_ohm=z)
        info=cutout.solve(data,out,bank=True)
        info["route_metadata"]=dict(nets=pairs)
        info["warnings"].append("First field sample and conductor loss fractions use near lane 1 differential drive.")
        hz=np.asarray(info.pop("frequency_hz"))
        s=np.array(info.pop("s_real"))+1j*np.array(info.pop("s_imag"))
    elif kind=="independent":
        if set(data)!={"paths"} or len(data["paths"])!=lanes:
            raise ValueError(f"Supply {lanes} independent four-port paths.")
        hz=f
        info=dict(paths=[],warnings=["Independent lane section excludes all inter-lane coupling within that section."])
        for i,path in enumerate(data["paths"]):
            if set(path)!={"file","order"} or len(path["order"])!=4:
                raise ValueError("Each path needs a file and four port numbers in near P/N, far P/N order.")
            hz,lane,metadata=bankio.read(path,hz,z)
            if i==0:
                if len(hz)*(4*lanes)**2>5_000_000:
                    raise ValueError("Reduce lanes or frequency samples in the independent lane assembly.")
                s=np.zeros((len(hz),4*lanes,4*lanes),complex)
            p=np.array([2*i,2*i+1,2*lanes+2*i,2*lanes+2*i+1])
            s[:,p[:,None],p]=lane
            info["paths"].append(metadata)
            info["warnings"].extend(metadata["notices"])
    elif kind=="demo_connector":
        if data:
            raise ValueError("Replace the demo connector with a mapped Touchstone section.")
        hz=f if f is not None else _frequencies({})
        s=_demo(hz,z,lanes)
        info=dict(warnings=["Synthetic connector placeholder. Do not use this result for OSFP hardware correlation."])
    elif kind in ("bundle","kicad"):
        from . import bundle
        if f is None:
            f=_frequencies({})
        if set(data)&{"start_hz","stop_hz","points","frequency_hz","z0_ohm"}:
            raise ValueError("Put frequency and reference settings at the top level.")
        if data.get("lanes",lanes)!=lanes:
            raise ValueError("Section lanes must match the channel lane count.")
        data.update(lanes=lanes)
        if lanes==1 and kind=="bundle":
            data.setdefault("pair_gap_mm",data.get("gap_mm"))
        route=None
        if kind=="kicad":
            from .routebank import extract
            data=extract(data)
            route=data.pop("route_metadata",None)
        data.update(frequency_hz=f.tolist(),z0_ohm=z)
        info=bundle.solve(data)
        info["geometry"]={k:v for k,v in data.items() if k.endswith("_mm") or k in
                          ("kind","rho_ohm_m","cells_per_height","padding_heights")}
        hz=np.asarray(info.pop("frequency_hz"))
        s=np.array(info.pop("s_real"))+1j*np.array(info.pop("s_imag"))
        if route is not None:
            info["route_metadata"]=route
    else:
        raise ValueError("Choose kicad, bundle, cutout, touchstone, independent or demo_connector.")
    if len(hz)<2 or s.shape!=(len(hz),4*lanes,4*lanes) or not np.isfinite(s).all():
        raise ValueError(f"Invalid {4*lanes}-port network.")
    if f is not None and not np.array_equal(f,hz):
        raise ValueError("Section grid mismatch.")
    return hz,s,dict(name=name,type=kind,details=info,**diagnostics(s))


def _write_differential(path,f,m,z):
    """SDD submatrix at twice the real single-ended reference, common ports matched."""
    import skrf as rf
    n=m.shape[1]//4
    block=rf.Network(f=f,f_unit="hz",s=m[:,:2*n,:2*n],z0=2*z)
    block.port_names=[f"{end}_D{i+1}" for end in ("near","far") for i in range(n)]
    block.write_touchstone(filename=str(path),form="ri",write_z0=False)


def solve(spec,out):
    from . import bankio
    out=Path(out)
    out.mkdir(parents=True,exist_ok=True)
    from .hybrid import expand
    from . import bankmesh
    lanes=spec.get("lanes",8)
    if type(lanes)!=int or not 1<=lanes<=1024:
        raise ValueError("Specify 1 to 1024 differential lanes.")
    sections=[s for item in spec["sections"] for s in (expand(item,lanes=lanes) if item["type"]=="hybrid" else [item])]
    labels=spec.get("labels",[f"Lane {i+1}" for i in range(lanes)])
    if not isinstance(labels,list) or len(labels)!=lanes or not all(isinstance(a,str) and a and a[0].isalnum() and len(a)<=64 for a in labels) or len(set(labels))!=lanes:
        raise ValueError(f"Specify {lanes} unique lane labels starting with a letter or digit.")
    z=float(spec.get("z0_ohm",50))
    baud=float(spec["baud_GBd"])
    if not np.isfinite([baud,z]).all() or min(baud,z)<=0 or not 1<=len(sections)<=32:
        raise ValueError("Use positive baud_GBd and z0_ohm and 1..32 sections.")
    unknown=set(spec)-{"lanes","sections","baud_GBd","labels","z0_ohm","reference","frequency_hz","start_hz","stop_hz","points","planes","mesh_check","via_convergence","plane_coupling","internal_plane"}
    if unknown:
        raise ValueError("Unsupported osfp settings: "+str(sorted(unknown)))
    f=_frequencies(spec) if set(spec)&{"start_hz","stop_hz","points","frequency_hz"} else None
    reference=None
    notices=[]
    results=dict(lane_count=lanes,port_count=4*lanes,channel_file=f"channel.s{4*lanes}p",baud_GBd=baud,nyquist_Hz=baud*5e8,z0_ohm=z,labels=labels,planes=spec.get("planes",{}),
                 sections=[],lanes=[],warnings=notices)
    sources=[source for item in sections for source in
             ([_mapped(item,lanes)] if item["type"]=="touchstone" else item["paths"] if item["type"]=="independent" else [])]
    if lanes==1:
        notices.append("One differential pair has no aggressors. Crosstalk metrics omitted.")
    if "reference" in spec:
        ref=_mapped(spec["reference"],lanes)
        digest=hashlib.sha256(Path(ref["file"]).read_bytes()).digest()
        if any(hashlib.sha256(Path(item["file"]).read_bytes()).digest()==digest for item in sources):
            raise ValueError("Reference data must be independent of the modeled sections.")
        f,reference,info=bankio.read(ref,f,z)
        results["reference"]=dict(details=info,**diagnostics(reference))
        notices.extend(info["notices"])
        if results["reference"]["max_singular_value"]>1.00001:
            notices.append("Reference exceeds sampled passivity.")
        if not results["planes"]:
            notices.append("Confirm identical launch planes and port polarity. No automatic reference-plane alignment.")
    if f is None and sources:
        f=bankio.read(sources[0],None,z)[0]
    if f is not None and not 2<=len(f)<=4096:
        raise ValueError("Use 2..4096 frequencies.")
    if reference is None and (out/"comparison.csv").exists():
        raise ValueError("This folder contains a previous comparison. Choose a fresh output directory.")
    if all(item["type"] in ("bundle","kicad","cutout") for item in sections):
        notices.append("PCB traces only. Connector bodies are excluded. Check launch definitions.")
    policy=spec.get("via_convergence")
    if "via_convergence" in spec:
        bankmesh.validate(policy,sections)
        notices.append("Via checks vary local XY resolution only. Verify depth, terminal profiles and window placement separately.")
    check=spec.get("mesh_check",False)
    if type(check)!=bool or (check and not any(i["type"] in ("bundle","kicad") for i in sections)):
        raise ValueError("mesh_check requires a boolean and a geometric section when enabled.")
    if check and any(item["type"]=="cutout" for item in sections):
        raise ValueError("Use separate 3D window mesh sweeps. mesh_check only refines quasi-TEM sections.")
    if any(item["type"]=="hybrid" for item in spec["sections"]):
        notices.append("Hybrid sections use matched terminal planes. Check modal truncation and shift each window boundary for sensitivity.")
    count=0
    opts={} if lanes==8 else {"lanes":lanes}
    chain=coarse=prior_chain=None
    internal=spec.get("internal_plane")
    blocks=[]
    if "internal_plane" in spec:
        if (not isinstance(internal,dict) or set(internal)!={"plane","incidence","joins"}
                or "plane_coupling" in spec or any("plane_coupling" in item for item in sections)
                or check or policy):
            raise ValueError("Use internal_plane with plane, incidence and joins on a fixed channel without other plane coupling.")
        joins=internal["joins"]
        if (not isinstance(joins,list) or not joins or any(type(i)!=int or not 1<=i<len(sections) for i in joins)
                or joins!=sorted(set(joins))):
            raise ValueError("Use unique increasing internal joins after one-based section numbers.")
    verified=0
    for item in sections:
        if item["type"]=="cutout":
            count+=1
        prior=None
        if policy and item["type"]=="cutout":
            s,details,prior=bankmesh.window(item,f,z,out if count==1 else None,policy,labels)
            verified+=int(prior is not None)
        else:
            f,s,details=_section(item,f,z,out if count<=1 else None,**opts)
        if policy:
            block=s if prior is None else prior
            prior_chain=block if prior_chain is None else bankio.cascade(prior_chain,block)
        if item["type"]=="cutout":
            details["field_export"]="field.vtu" if count==1 else None
        info=details["details"]
        notices.extend(info.get("warnings",[]))
        notices.extend(info.get("notices",[]))
        notices.extend(info.get("route_metadata",{}).get("warnings",[]))
        if details["max_singular_value"]>1.00001:
            notices.append(str(details["name"])+" exceeds sampled passivity.")
        if check:
            previous=s
            if item["type"] in ("bundle","kicad"):
                cells=item.get("cells_per_height",8)
                if cells<8:
                    raise ValueError("Use at least 8 cells_per_height for mesh_check.")
                _,previous,old=_section(dict(item,cells_per_height=cells//2),f,z,**opts)
                details["mesh_check"]=dict(coarse_cells=cells//2,fine_cells=cells,
                        coarse_nodes=old["details"]["mesh"]["nodes"],fine_nodes=info["mesh"]["nodes"])
            coarse=previous if coarse is None else bankio.cascade(coarse,previous)
        if internal:
            blocks.append(s)
        chain=s if chain is None else bankio.cascade(chain,s)
        results["sections"].append(details)
    if not np.isfinite(chain).all():
        raise ValueError("Nonfinite cascaded network.")
    if internal:
        from .plane_coupling import distributed,impedance
        series,info=impedance({key:internal[key] for key in ("plane","incidence")},f,2*lanes*len(joins))
        coupled,residual=distributed(blocks,joins,series,z)
        info.update(joins=joins,connection_residual=residual,
                    peak_complex_change=float(abs(coupled-chain).max()))
        results["internal_plane"]=info
        bankio.write(out/results["channel_file"].replace("channel.","uncoupled."),f,chain,z)
        control_modes=modes(chain)
        chain=coupled
        notices.extend(info["warnings"])
        notices.append("Shared plane feedback uses section currents at the selected joins. Check contact placement and overlapping local return impedance.")
    if "plane_coupling" in spec:
        from .plane_coupling import impedance,connect
        if any("plane_coupling" in item for item in sections):
            raise ValueError("Choose section or channel plane coupling to avoid double counting.")
        series,info=impedance(spec["plane_coupling"],f,4*lanes)
        chain=connect(chain,series,z)
        if check:
            coarse=connect(coarse,series,z)
        if policy:
            prior_chain=connect(prior_chain,series,z)
        results["plane_coupling"]=info
        notices.extend(info["warnings"])
        notices.append("External series plane impedance uses the supplied contact incidence. Exclude overlapping return paths.")
    m=modes(chain)
    if policy:
        if not verified:
            raise ValueError("No plated barrels in the bank windows for via_convergence.")
        changes=bankmesh.peaks(f,m,modes(prior_chain),labels)
        reasons=bankmesh.failures(changes,policy["limits"])
        if reasons:
            raise ValueError("Cascaded bank exceeds via mesh limits. "+", ".join(reasons))
        results["via_mesh_check"]=dict(windows=verified,peaks=changes,limits=policy["limits"])
    curves=quantities(f,m)
    results.update(diagnostics(chain),samples=len(f),synthetic_connector=any(item["type"]=="demo_connector" for item in sections))
    if results["max_singular_value"]>1.00001:
        notices.append("Combined network exceeds the sampled passivity bound.")
    if abs(np.diff(curves["phase_deg"],axis=0)).max()>140 or curves["IL_dB"].max()>60:
        notices.append("Coarse phase sampling or a transmission null can corrupt group delay.")
    ny=results["nyquist_Hz"]
    in_band=f[0]<=ny<=f[-1]
    if not in_band:
        notices.append("Nyquist outside sweep. No extrapolation or Nyquist values.")
    if in_band and not np.any(f==ny):
        notices.append("Nyquist values use linear interpolation of reported metrics. Include Nyquist in the grid for exact samples.")
    def sample(values,i):
        return {k:float(np.interp(ny,f,v[:,i])) for k,v in values.items()}
    charts=[]
    def plot(data,key,title,unit="dB"):
        charts.append(_chart(f,title,unit,{a:data[key][:,i] for i,a in enumerate(labels)}))
    for key,title in [("IL_dB","Differential insertion loss"),("RL_near_dB","Near return loss"),
                      ("RL_far_dB","Far return loss"),("PSNEXT_dB","Power-sum NEXT"),
                      ("PSFEXT_dB","Power-sum FEXT"),("Scd21_dB","Through differential-to-common conversion")]:
        if key in curves:
            plot(curves,key,title)
    plot(curves,"delay_ps","Differential group delay","ps")
    if internal:
        impact=compare(m,control_modes)
        control_curves=quantities(f,control_modes)
        for k in ("PSNEXT_dB","PSFEXT_dB","delay_ps"):
            if k in curves:
                impact["delta_"+k]=curves[k]-control_curves[k]
        _table(out/"plane_impact.csv",labels,f,impact)
        for key,title in [("delta_IL_dB","insertion loss"),("delta_RL_near_dB","near return loss"),
                          ("delta_PSNEXT_dB","PSNEXT"),("delta_PSFEXT_dB","PSFEXT")]:
            if key in impact:
                plot(impact,key,"Shared plane change in "+title)
    if check:
        differences=compare(m,modes(coarse))
        results["mesh_change"]={}
        for key,values in differences.items():
            k,i=np.unravel_index(abs(values).argmax(),values.shape)
            results["mesh_change"][key]=dict(max_absolute=float(abs(values[k,i])),lane=labels[i],frequency_Hz=float(f[k]))
        results["mesh_max_IL_change_dB"]=results["mesh_change"]["delta_IL_dB"]["max_absolute"]
        results["mesh_max_complex_reflection_change"]=max(results["mesh_change"][k]["max_absolute"]
                                                         for k in ("complex_Sdd11_error","complex_Sdd22_error"))
        plot(differences,"delta_IL_dB","Mesh sensitivity (fine minus coarse IL)")
        notices.append("Two mesh densities compared. Check padding and further refinement independently.")
    _table(out/"sweep.csv",labels,f,curves)
    mr=modes(reference) if reference is not None else None
    _connector_summary(f,m,labels,out/"crosstalk.csv",mr)
    if reference is not None:
        external=quantities(f,mr)
        delta=compare(m,mr)
        for i,label in enumerate(labels):
            valid=(curves["IL_dB"][:,i]<40)&(external["IL_dB"][:,i]<40)
            if np.any(valid) and np.mean(abs(delta["phase_error_deg"][valid,i])>165)>.9:
                notices.append(label+" has a persistent near-180 degree phase difference. Check P/N orientation and planes.")
        for key in ("PSNEXT_dB","PSFEXT_dB","Scd21_dB","delay_ps"):
            if key in curves:
                delta["delta_"+key]=curves[key]-external[key]
        combined={**{"model_"+k:v for k,v in curves.items()},**{"ref_"+k:v for k,v in external.items()},**delta}
        _table(out/"comparison.csv",labels,f,combined)
        for key,title,unit in [("delta_IL_dB","Model minus reference · insertion loss","dB"),
                               ("complex_Sdd11_error","Near complex reflection error","absolute"),
                               ("complex_Sdd22_error","Far complex reflection error","absolute"),
                               ("phase_error_deg","Forward transmission phase error","degrees")]:
            plot(delta,key,title,unit)
        if results["synthetic_connector"]:
            notices.append("Demo connector is active during comparison. Replace it with the actual model.")
    for i,label in enumerate(labels):
        row=dict(label=label,ports=[2*i+1,2*i+2,2*i+2*lanes+1,2*i+2*lanes+2],
                 worst_IL_dB=float(curves["IL_dB"][:,i].max()),
                 min_RL_dB=float(min(curves[k][:,i].min() for k in ("RL_near_dB","RL_far_dB"))))
        if in_band:
            row["nyquist"]=sample(curves,i)
        if reference is not None:
            row["max_errors"]={}
            for key,val in delta.items():
                k=int(abs(val[:,i]).argmax())
                row["max_errors"][key]=dict(absolute=float(abs(val[k,i])),frequency_Hz=float(f[k]))
            if in_band:
                row["reference_nyquist"]=sample(external,i)
                row["difference_nyquist"]=sample(delta,i)
            charts.append(_chart(f,label+" · insertion and near return loss","dB",
                    {"IL model":curves["IL_dB"][:,i],"IL reference":external["IL_dB"][:,i],
                     "RL model":curves["RL_near_dB"][:,i],"RL reference":external["RL_near_dB"][:,i]}))
        p=np.array(row["ports"])-1
        network.write(out/f"lane{i+1}.s4p",f,chain[:,p,:][:,:,p],z)
        results["lanes"].append(row)
    if in_band:
        results["worst_nyquist_IL_dB"]=max(v["nyquist"]["IL_dB"] for v in results["lanes"])
        results["nyquist_delay_spread_ps"]=float(np.ptp([v["nyquist"]["delay_ps"] for v in results["lanes"]]))
    results["warnings"]=list(dict.fromkeys(notices))
    bankio.write(out/results["channel_file"],f,chain,z)
    results["differential_file"]=f"differential.s{2*lanes}p"
    results["differential_z0_ohm"]=2*z
    _write_differential(out/results["differential_file"],f,m,z)
    (out/"model.json").write_text(json.dumps(spec,indent=2,allow_nan=False),encoding="utf8")
    if internal:
        (out/"internal_plane.json").write_text(json.dumps(results["internal_plane"],indent=2,allow_nan=False),encoding="utf8")
    _ports(out,results)
    _render(out,results,charts)
    return results


def _ports(out,results):
    half=2*len(results["labels"])
    with (out/"ports.csv").open("w",newline="",encoding="utf8") as stream:
        w=csv.writer(stream)
        w.writerow(["section","channel_port","end","lane","polarity","source_port","source_name"])
        sections=[(i+1,s["details"]) for i,s in enumerate(results["sections"])]
        if "reference" in results:
            sections.append(("reference",results["reference"]["details"]))
        for section,data in sections:
            nets=data.get("route_metadata",{}).get("nets")
            names=data.get("port_names",[None]*(2*half))
            for j in range(2*half):
                lane=j%half//2
                name=nets[lane][j%2] if nets else names[j]
                source_port=data["order"][j] if "order" in data else j+1
                if "paths" in data:
                    path=data["paths"][lane]
                    k=j%2+2*(j//half)
                    name=path["port_names"][k]
                    source_port=path["order"][k]
                if name and name.lstrip().startswith(("=","+","-","@")):
                    name="'"+name
                w.writerow([section,j+1,"near" if j<half else "far",results["labels"][lane],
                            "PN"[j%2],source_port,name])


def _render(out,results,charts):
    from html import escape
    path=out/"report.html"
    acceptance=[]
    policy=results.get("via_mesh_check")
    if policy:
        for i,section in enumerate(results["sections"],1):
            study=section["details"].get("via_convergence")
            if study:
                rows=study["history"][1:]
                ratios={k:[row["peaks"][k]["value"]/limit for row in rows] for k,limit in policy["limits"].items() if k in rows[0]["peaks"]}
                ratios["Limit"]=[1.]*len(rows)
                charts.append(dict(name=f"Section {i} via mesh change relative to limit",
                                   x=[r["free_edges"] for r in rows],xunit="edges",yunit="ratio",lines=ratios))
        for key,row in results["via_mesh_check"]["peaks"].items():
            label=f"{row['drive_end']} {row['driven']} to {row['output_end']} {row['observed']}"
            acceptance.append(dict(comparison=label,metric=key,value=row["value"],
                                   limit=policy["limits"][key],passed=row["value"]<=policy["limits"][key]))
    report.render(path,f"{len(results['labels'])} differential pair(s) | {results['port_count']} ports",results,charts,acceptance=acceptance)
    parts=['<section style="overflow:auto"><h3>Channel review</h3>']
    parts.append(f'<p>Full network <b>{results["channel_file"]}</b> at {results["z0_ohm"]:g} ohms per port. '
                 f'Differential network <b>{results["differential_file"]}</b> at {results["differential_z0_ohm"]:g} ohms '
                 'with common-mode ports matched. Near lanes precede far lanes.</p>')
    parts.extend('<p style="color:#92420d">'+escape(msg)+'</p>' for msg in results["warnings"])
    if "nyquist" in results["lanes"][0]:
        compare_ref="reference" in results
        parts.append(f'<h3>At {results["nyquist_Hz"]/1e9:g} GHz (Nyquist)</h3>'
                     '<p>Positive loss in dB. Coupling in dB. Differences are model minus reference.</p>'
                     '<style>table{border-collapse:collapse;width:100%;font-variant-numeric:tabular-nums}'
                     'td,th{padding:8px;text-align:right;border-bottom:1px solid #dae4ef}'
                     'th:first-child{text-align:left}thead{background:#e8f2f4}</style>'
                     '<table><thead><tr><th>Lane</th><th>IL</th><th>Near RL</th><th>Far RL</th>'
                     '<th>PSNEXT</th><th>PSFEXT</th><th>Delay (ps)</th>')
        if compare_ref:
            parts.append('<th>Ref IL</th><th>IL diff</th><th>Near RL diff</th><th>Far RL diff</th>')
        parts.append('</tr></thead><tbody>')
        for row in results["lanes"]:
            vals=[row["nyquist"].get(k) for k in ("IL_dB","RL_near_dB","RL_far_dB","PSNEXT_dB","PSFEXT_dB","delay_ps")]
            if compare_ref:
                vals.append(row["reference_nyquist"]["IL_dB"])
                vals.extend(row["difference_nyquist"][k] for k in ("delta_IL_dB","delta_RL_near_dB","delta_RL_far_dB"))
            parts.append('<tr><th>'+escape(row["label"])+'</th>'+''.join(f'<td>{v:.3f}</td>' if v is not None else '<td>N/A</td>' for v in vals)+'</tr>')
        parts.append('</tbody></table>')
    parts.append('</section>')
    path.write_text(path.read_text(encoding="utf8").replace("<article>","".join(parts)+"<article>",1),encoding="utf8")
