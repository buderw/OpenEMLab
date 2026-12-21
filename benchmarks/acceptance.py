"""Build an offline SI-1 diagnostic report from saved solver runs and measurements."""
import argparse
import csv
import hashlib
import json
from html import escape
from pathlib import Path

import numpy as np
import skrf as rf

from benchmarks import stepped_holdout as coupons
from emlab import acceptance as si


def traces(rows):
    def col(k):
        return np.array([float(x[k]) for x in rows])
    def trace(k):
        return col(k+"_real")+1j*col(k+"_imag")
    return col,trace


def score(root,fetch=False):
    out=root/"acceptance"
    out.mkdir(parents=True,exist_ok=True)
    checks=[]
    missing={}
    hashes={}
    details={}

    def record(label,rows):
        if not rows:
            raise ValueError("No available checks")
        checks.extend(dict(case=label,**row) for row in rows)

    def source(name):
        p=root/name
        hashes[name]=hashlib.sha256(p.read_bytes()).hexdigest()
        return p

    def table(name):
        with source(name).open(encoding="utf-8-sig",newline="") as stream:
            rows=list(csv.DictReader(stream))
        counts={"ring/comparison.csv":3,"itera/results.csv":108,"stripline_materials/results.csv":9,
                "field_holdout/comparison.csv":2500,"mtrl/comparison.csv":279}
        if not rows or len(rows)!=counts.get(name,19 if name.startswith("meander_compare/") else len(rows)):
            raise ValueError("Empty or incomplete table")
        return rows

    def attempt(name,fn,*args):
        try:
            fn(*args)
        except (OSError,ValueError,KeyError,IndexError,TypeError,RuntimeError,ArithmeticError,
                np.linalg.LinAlgError,csv.Error) as exc:
            missing[name]=str(exc)

    def experiment(name,read,*args):
        f,r,models,meta=read(*args)
        details[name]=dict(meta,samples=len(f),band_hz=[float(f[0]),float(f[-1])])
        data={"Hz":f}
        for label,x in {"measured":r,**models}.items():
            for i,y in enumerate(x.reshape(len(f),-1).T):
                prefix=label+"_S"+("11","12","21","22")[i]
                data[prefix+"_real"]=y.real
                data[prefix+"_imag"]=y.imag
        np.savetxt(out/(name+".csv"),np.column_stack(list(data.values())),delimiter=",",
                   header=",".join(data),comments="")
        if r.ndim==3:
            record(name+" measured",si.integrity(f,r))
        for label,x in models.items():
            if x.ndim==1:
                record(name+" "+label,si.reflection(f,x,r))
                continue
            for band,use in [("full",f>0),("above 3 GHz",f>3e9)]:
                rows=[]
                for i,j in np.ndindex(2,2):
                    test=si.reflection if i==j else si.transmission
                    rows+=test(f[use],x[use,i,j],r[use,i,j],f"S{i+1}{j+1}")
                record(name+" "+label+" "+band,rows)

    attempt("stepped",experiment,"stepped",coupons.stepped,root/"coupon_transfer",fetch)
    for size in ("short","long"):
        key="stub_"+size
        attempt(key,experiment,key,coupons.stub,root/"gerber2ems/examples",size)

    def measured(name):
        field=name=="field_holdout"
        col,t=traces(table(name+"/comparison.csv"))
        f=col("frequency_hz" if field else "frequency_Hz")
        s="SDD" if field else "S"
        for model in (["Nominal","Extended fit"] if field else
                      ["Static","Complex dispersion","Complex with steps"]):
            measured_through=t("Measured_"+s+"21")
            nulls=abs(measured_through)<10**(-30/20)
            if nulls.any():
                delta=abs(measured_through-t(model+"_"+s+"21"))
                details[name+" "+model]=dict(excluded_samples=int(nulls.sum()),
                    excluded_complex_peak=float(delta[nulls].max()),
                    excluded_complex_peak_hz=float(f[nulls][delta[nulls].argmax()]))
            high=20 if field else 3
            for band,use in [("full",f>0),(f"above {high} GHz",f>high*1e9)]:
                rows=[]
                for ij in ("11","22","21"):
                    test=si.transmission if ij=="21" else si.reflection
                    pred=ij if field or ij!="22" else "11"
                    rows+=test(f[use],t(model+"_"+s+pred)[use],t("Measured_"+s+ij)[use],s+ij)
                record(name+" "+model+" "+band,rows)

    def meander(name):
        col,t=traces(table("meander_compare/"+name+"/comparison.csv"))
        for model in ("fine","pad_fine"):
            record(name+" "+model,si.reflection(col("frequency_Hz"),t(model),t("VNA")))

    for name in ("mtrl","field_holdout"):
        attempt(name,measured,name)
    for name in ("meander_loose","meander_tight"):
        attempt(name,meander,name)

    def controls(name):
        rows=[]
        for x in table(name+("/comparison.csv" if name=="ring" else "/results.csv")):
            if name=="ring":
                for k in ("isolated error %","loaded error %","masked scenario error %"):
                    rows.append(si.check(x["mode"]+" "+k,abs(float(x[k])),2))
            elif x["cells"]=="36":
                if name=="stripline_materials":
                    rows.append(si.check(x["material"]+" "+x["model"]+" Dk %",
                                         abs(float(x["error_pct"])),2))
                elif x["model"]=="All faces":
                    rows.append(si.check(x["line"]+" loss dB",abs(float(x["error_dB"])),
                                         .5,float(x["GHz"])*1e9))
        record(name,rows)

    for name in ("ring","stripline_materials","itera"):
        attempt(name,controls,name)

    def network(path):
        n=rf.Network(str(source(path)))
        if not np.allclose(n.z0,50,rtol=0,atol=1e-9):
            raise ValueError("Expected 50 ohm single-ended reference")
        return n

    def bus(folder,filename,label):
        path=folder+"/"+filename
        n=network(path)
        ports=table("lp5bus/ports.csv")
        expected=np.arange(6,17)*5e8 if folder.startswith("lp5multi/") else np.linspace(2e8,8e9,40)
        pins=[x["pin"] for x in ports]
        if ([int(x["port"]) for x in ports]!=list(range(1,187)) or
                len(set(pins))!=186 or "" in pins or n.s.shape!=(len(expected),186,186)):
            raise ValueError("Invalid bus shape or pin map")
        summary=json.loads(source(folder+"/summary.json").read_text(encoding="utf8"))
        proof=summary["roundtrip"]
        if (proof["sha256"]!=hashes[path] or proof["entries"]!=n.s.size
                or n.port_names!=[x["signal"]+"_"+x["pin"] for x in ports]
                or not np.array_equal(n.f,expected)):
            raise ValueError("Touchstone round trip does not match current export")
        if folder!="lp5bus":
            if summary["sha256"]!=json.loads(source("lp5bus/summary.json").read_text())["sha256"]:
                raise ValueError("Board revisions differ")
            overlaps=table(folder+"/overlaps.csv")
            if len(overlaps)!=summary["spans"] or summary["paired_signals"]!=75:
                raise ValueError("Incomplete parallel-run inventory")
        record(label,si.integrity(n.f,n.s,summary.get("max_relative_residual"))+[
            si.check("Maximum export error",abs(proof["max_error"]),1e-9),
            si.check("Signal count difference",abs(len({x["signal"] for x in ports})-75),0)])

    attempt("LPDDR5 screen",bus,"lp5bus","screen.s186p","LPDDR5 uncoupled screen")
    attempt("LPDDR5 parallel",bus,"lp5coupled","parallel.s186p","LPDDR5 parallel screen")
    for sub in ("","/return26_intact","/return26_open"):
        label="LPDDR5 multi"+sub
        attempt(label,bus,"lp5multi"+sub,"multi.s186p",label)

    def clusters():
        from benchmarks.lpddr5_clusters import evidence
        folder="lp5multi/return26_intact/clusters"
        meta=json.loads(source(folder+"/summary.json").read_text())
        plans=json.loads(source("lp5clusters/plans.json").read_text())
        if (meta["sha256"]!=plans["board"] or meta["cluster_count"]!=len(plans["plans"])
                or len(plans["plans"])!=4):
            raise ValueError("Unexpected cluster inventory or board")
        for plan in plans["plans"]:
            name=plan["vias"][0]
            if meta["cluster_proofs"][name]!=evidence(plan,root/"lp5clusters"):
                raise ValueError("Changed via cluster inputs")
            field=json.loads(source(f"lp5clusters/{name}/field.json").read_text())
            s=np.array(field["s_real"])+1j*np.array(field["s_imag"])
            if s.shape!=(11,12,12) or not np.array_equal(field["frequency_hz"],np.arange(6,17)*5e8):
                raise ValueError("Incorrect via field grid")
            record(name,si.integrity(field["frequency_hz"],s,field["max_relative_residual"]))
        bus(folder,"multi.s186p","LPDDR5 with DQ clusters")

    attempt("LPDDR5 DQ clusters",clusters)
    def strobes():
        from benchmarks.lpddr5_strobes import CASES
        folder="lp5multi/return26_intact/clusters/strobes"
        meta=json.loads(source(folder+"/summary.json").read_text())
        prior=json.loads(source("lp5multi/return26_intact/clusters/summary.json").read_text())
        if meta["field_blocks"]!=7 or meta["cluster_proofs"]!=prior["cluster_proofs"]:
            raise ValueError("Incomplete strobe assembly")
        t=np.array([[1,-1,0,0],[0,0,1,-1]])/np.sqrt(2)
        for key in CASES:
            prefix=f"lp5strobes/{key}/"
            saved=json.loads(source(prefix+"solution.json").read_text())
            if saved["board"]!=meta["sha256"]:
                raise ValueError("Mismatched board")
            matrices=[]
            for level in (4,6,8):
                r=saved["result"] if level==6 else json.loads(source(prefix+f"mesh{level}.json").read_text())
                f=np.array(r["frequency_hz"])
                expected=np.arange(6,17)*5e8 if level==6 else np.array([3e9,5.5e9,8e9])
                if (not np.array_equal(f,expected) or
                        [(p["net"],p["signal"],p["end"]) for p in r["ports"]]!=[
                            (p["net"],p["signal"],p["end"]) for p in saved["result"]["ports"]]):
                    raise ValueError("Changed strobe grid or ports")
                s=np.array(r["s_real"])+1j*np.array(r["s_imag"])
                record(f"{key} supplemental mesh {level}",si.integrity(f,s,r["max_relative_residual"]))
                matrices.append(t@(s[[0,5,10]] if level==6 else s)@t.T)
            for label,a,b in zip(("4 to 6","6 to 8"),matrices,matrices[1:]):
                record(f"{key} supplemental {label}",si.convergence(f,a,b))
        full=[]
        for stem in ("mesh8full","mesh9","mesh10"):
            r=json.loads(source("lp5strobes/A.RDQS1/"+stem+".json").read_text())
            f=np.array(r["frequency_hz"])
            if not np.array_equal(f,np.arange(6,17)*5e8):
                raise ValueError("Unexpected A.RDQS1 frequency grid")
            s=np.array(r["s_real"])+1j*np.array(r["s_imag"])
            record("A.RDQS1 "+stem,si.integrity(f,s,r["max_relative_residual"]))
            full.append(t@s@t.T)
        for label,a,b in zip(("8 to 9","9 to 10"),full,full[1:]):
            record("A.RDQS1 full grid "+label,si.convergence(f,a,b))
        for path in ("A.RDQS1/mesh10.json","B.RDQS0/solution.json"):
            if meta["strobe_proofs"][path]!=hashes["lp5strobes/"+path]:
                raise ValueError("Strobe response changed after export")
        bus(folder,"multi.s186p","LPDDR5 with seven 3D blocks")

    attempt("Supplemental strobes",strobes)
    def cluster_mesh():
        plans=json.loads(source("lp5clusters/plans.json").read_text())["plans"]
        if len(plans)!=4:
            raise ValueError("Missing via groups")
        for plan in plans:
            name=plan["vias"][0]
            folder=f"lp5clusters/{name}/"
            base=json.loads(source(folder+"field.json").read_text())
            indices=[0,5,10]
            f=np.array(base["frequency_hz"])[indices]
            previous=(np.array(base["s_real"])+1j*np.array(base["s_imag"]))[indices]
            for level in (6,8):
                refined=json.loads(source(folder+f"refined{level}.json").read_text())
                s=np.array(refined["s_real"])+1j*np.array(refined["s_imag"])
                if (not np.array_equal(f,refined["frequency_hz"]) or s.shape!=previous.shape
                    or [(p["net"],p["signal"],p["end"]) for p in refined["ports"]]!=[
                        (p["net"],p["signal"],p["end"]) for p in base["ports"]]):
                    raise ValueError("Changed field terminal order or grid")
                rows=si.integrity(f,s,refined["max_relative_residual"])
                rows.append(si.peak("Peak absolute matrix change",abs(s-previous).max(axis=(1,2)),.02,f))
                record(f"{name} refinement {level}",rows)
                previous=s

    attempt("LPDDR5 branch refinement",cluster_mesh)

    def cluster_walls():
        plans=json.loads(source("lp5clusters/plans.json").read_text())["plans"]
        for plan in plans:
            name=plan["vias"][0]
            folder=f"lp5clusters/{name}/"
            base=json.loads(source(folder+"field.json").read_text())
            probe=json.loads(source(folder+"radiation.json").read_text())
            indices=[0,6,10]
            f=np.array(base["frequency_hz"])[indices]
            if (probe["sidewalls"]!="radiation" or probe["ports"]!=base["ports"]
                    or not np.array_equal(f,probe["frequency_hz"])):
                raise ValueError("Invalid wall comparison")
            a=(np.array(base["s_real"])+1j*np.array(base["s_imag"]))[indices]
            b=np.array(probe["s_real"])+1j*np.array(probe["s_imag"])
            rows=si.integrity(f,b,probe["max_relative_residual"])
            rows.append(si.peak("Wall sensitivity",abs(a-b).max(axis=(1,2)),.02,f))
            record(name+" radiation",rows)

    attempt("LPDDR5 branch sidewalls",cluster_walls)
    def isolation():
        evidence=json.loads(source("lp5coupled/isolation.json").read_text())
        summary=json.loads(source("lp5coupled/summary.json").read_text())
        if (evidence["board_sha256"]!=summary["sha256"] or
                evidence["reference_sha256"]!=hashes.get("lp5bus/screen.s186p") or
                evidence["entries"]!=40*186**2):
            raise ValueError("Inconsistent bus isolation evidence")
        record("LPDDR5 zero mutual coupling",[
            si.check("Relative residual",abs(evidence["max_relative_residual"]),1e-8),
            si.check("Graph subdivision complex change",abs(evidence["max_complex_change"]),
                     1e-6,evidence["peak_hz"])])
    attempt("LPDDR5 isolation",isolation)
    cache={}
    def differential(name):
        if name not in cache:
            path="lp5/"+name+"/"
            n=network(path+"channel.s4p")
            if (n.s.shape!=(11,4,4) or not np.array_equal(n.f,np.linspace(3e9,8e9,11))
                    or n.port_names!=["near+","near-","far+","far-"]):
                raise ValueError("Unexpected 4-port grid")
            meta=json.loads(source(path+"summary.json").read_text(encoding="utf8"))
            record(name,si.integrity(n.f,n.s,meta.get("max_relative_residual")))
            t=np.array([[1,-1,0,0],[0,0,1,-1]])/np.sqrt(2)
            cache[name]=(n.f,t@n.s@t.T)
        return cache[name]

    def compare(a,b):
        f,u=differential(a)
        _,v=differential(b)
        record(a+" vs "+b,si.convergence(f,u,v))

    for a,b in [("split","split80"),("split80","split60"),("b1","bw"),("step60","step45"),
                ("step45","step40"),("joined3d","split"),("joined3d","joined80"),
                ("joined80","split80"),("joined80","widesplit"),("split80","widesplit"),("striphybrid","stripfull"),
                ("striphybrid","stripcontrol"),("checkhybrid","checkcontrol"),
                ("striphybrid","checkhybrid"),("line2d","anchorline"),("short2d","shortanchor")]:
        attempt(a+" vs "+b,compare,a,b)

    for state in ("intact","open"):
        for left,right in ((35,30),(30,26)):
            a,b=[f"return{pitch}_{state}" for pitch in (left,right)]
            attempt(a+" vs "+b,compare,a,b)

    blockers=["No reviewed bus extraction covering all via and return paths.",
              "No qualified blind builds, fixture uncertainty or repeatability evidence.",
              "Time domain, port sensitivity and continuous band checks incomplete."]
    failures=sum(r["status"]=="FAIL" for r in checks)
    if missing:
        blockers.append(f"{len(missing)} unavailable comparisons.")
    if failures:
        blockers.append(f"{failures} of {len(checks)} diagnostic limits exceeded.")
    result=dict(profile="SI-1",release="BLOCKED",blockers=blockers,missing=missing,
                inputs=hashes,details=details,checks=checks)
    (out/"summary.json").write_text(json.dumps(result,indent=2,allow_nan=False),encoding="utf8")
    with (out/"checks.csv").open("w",newline="",encoding="utf8") as stream:
        writer=csv.DictWriter(stream,fieldnames=["case","metric","value","limit","status","peak_hz"])
        writer.writeheader()
        writer.writerows(checks)
    render(out,result)
    return result


def render(out,result):
    parts=["""<!doctype html><meta charset=utf-8><title>OpenEMLab SI-1</title>
<style>body{font:16px system-ui;color:#163148;margin:4% auto;width:92%;max-width:1100px}
table{width:100%;border-collapse:collapse}td,th{text-align:left;padding:7px}
tr:nth-child(even){background:#edf3fa}.FAIL,h1{color:#a32d19}.PASS{color:#097053}
th{background:#163148;color:white;position:sticky;top:0}</style>
<h1>SI-1 &middot; Release blocked</h1>
<p>Diagnostic comparisons include alternative models of the same hardware.
Counts do not measure solver coverage. The worst frequency is shown in GHz where applicable.</p>
<a href="summary.json">Evidence and hashes</a> &nbsp; <a href="checks.csv">All checks</a>"""]
    for msg in result["blockers"]:
        parts.append("<p>"+escape(msg)+"</p>")
    for name,msg in result["missing"].items():
        parts.append("<p>"+escape(name+" unavailable — "+msg)+"</p>")
    for name,meta in result["details"].items():
        if "excluded_samples" in meta:
            parts.append(f'<p>{escape(name)} · {meta["excluded_samples"]} samples below −30 dB, '
                         f'peak absolute complex transmission error {meta["excluded_complex_peak"]:.4g}</p>')
            continue
        if "calibrated_nonpassive" in meta:
            parts.append(f'<p>Stepped reference · {meta["calibrated_nonpassive"]} nonpassive samples '
                         f'after calibration, {meta["weak_separation"]} weakly separated standards. '
                         'Investigate calibration before attributing errors to the solver.</p>')
        parts.append(f'<a href="{name}.csv">{name} · {meta["samples"]} samples</a> &nbsp; ')
    parts.append("""<p>Stepped line uses two TRL lines without switch terms.
Stub loads are alternatives with unverified fixtures. Itera readings are approximate.</p>
<label><input type=checkbox onchange="document.querySelectorAll('tr.ok').forEach(r=>r.hidden=this.checked)">
Show failures only</label><table><tr><th>Case<th>Metric<th>Value<th>Limit<th>GHz<th>Result</tr>""")
    for r in result["checks"]:
        status=r["status"]
        freq=format(r["peak_hz"]/1e9,".5g") if "peak_hz" in r else ""
        css="ok" if status=="PASS" else "bad"
        parts.append(f'<tr class="{css}"><td>{escape(r["case"])}<td>{escape(r["metric"])}'
                     f'<td>{r["value"]:.8g}<td>{r["limit"]:g}<td>{freq}<td class="{status}">{status}</tr>')
    (out/"report.html").write_text("\n".join(parts)+"</table>",encoding="utf8")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runs",type=Path,default=Path("runs"))
    parser.add_argument("--fetch",action="store_true",help="Download missing pinned TRL inputs")
    parser.add_argument("--enforce",action="store_true",help="Exit nonzero while release is blocked")
    args=parser.parse_args()
    result=score(args.runs,args.fetch)
    print(result["release"],*result["blockers"],result["missing"],sep="\n")
    if args.enforce and result["release"]!="PASS":
        raise SystemExit(2)
