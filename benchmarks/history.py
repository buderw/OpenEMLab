"""Local immutable snapshots and trend exports for the public PCB controls."""
import csv
from datetime import datetime,timezone
from hashlib import sha256
import json
from pathlib import Path
import sqlite3
import zlib

import numpy as np
import skrf as rf

from benchmarks.teray_compare import common,db
from benchmarks.aisler_vna import PINS,CONTROL,MEASURED


def encode(data):
    return json.dumps(data,sort_keys=True,allow_nan=False,separators=(",",":"))


def fingerprint(data):
    return sha256(data).hexdigest()


def read(path):
    return json.loads(path.read_text(encoding="utf8"))


def score(f,s,reference=None):
    f,s=np.asarray(f),np.asarray(s)
    if (f.ndim!=1 or len(f)<2 or not np.all(np.diff(f)>0) or f[0]<=0 or
            s.shape!=(len(f),2) or not np.isfinite(s).all() or not np.isfinite(f).all()):
        raise ValueError("Expected two finite complex responses on an increasing positive grid")
    response=db(s[:,1])
    data=dict(points=len(f),grid=fingerprint(f.astype("<f8").tobytes()),best_GHz=f[response.argmax()]/1e9,
              best_dB=response.max(),GHz=(f/1e9).tolist(),s21=response.tolist(),s11=db(s[:,0]).tolist())
    if reference is None:
        return data
    if reference.nports!=2 or not np.allclose(reference.z0,50):
        raise ValueError("Expected a 50 ohm two-port reference")
    truth=reference.s[common(reference.f,f),:,0]
    if not np.isfinite(truth).all():
        raise ValueError("Nonfinite reference")
    ref=db(truth[:,1])
    phase=np.angle(s[:,1]*truth[:,1].conj(),deg=True)
    peak=ref.argmax()
    return dict(data,reference=ref.tolist(),reflection=db(truth[:,0]).tolist(),
                magnitude_p95_dB=np.percentile(abs(response-ref),95),
                phase_p95_deg=np.percentile(abs(phase),95),
                reflection_rms=np.sqrt(np.mean(abs(s[:,0]-truth[:,0])**2)),
                peak_sample_GHz=f[peak]/1e9,at_peak_dB=response[peak],measured_peak_dB=ref[peak],
                peak_error_dB=abs(response[peak]-ref[peak]))


class History:
    def __init__(self,folder):
        self.folder=folder
        folder.mkdir(parents=True,exist_ok=True)
        self.db=sqlite3.connect(folder/"history.sqlite",timeout=30)
        self.db.execute("""create table if not exists runs (
              seq integer primary key, id text unique, captured text, record text, evidence blob)""")

    def store(self,record,evidence):
        # The identifier excludes ingestion time. Re-importing the same archived files is harmless.
        payload=encode(record)
        key=fingerprint(payload.encode())
        with self.db:
            self.db.execute("insert or ignore into runs(id,captured,record,evidence) values(?,?,?,?)",
                            (key,datetime.now(timezone.utc).isoformat(),payload,zlib.compress(evidence)))

    def rows(self):
        return [dict(json.loads(record),seq=seq,id=key,captured=captured)
                for seq,key,captured,record in self.db.execute("select seq,id,captured,record from runs order by seq")]

    def export(self):
        rows=self.rows()
        flat=[{k:v for k,v in row.items() if not isinstance(v,(list,dict))} for row in rows]
        fields=["seq","family","label","origin","started","revision","seconds","status"]
        fields+=sorted(set().union(*(r.keys() for r in flat))-set(fields))
        with (self.folder/"iterations.csv").open("w",newline="",encoding="utf8") as stream:
            writer=csv.DictWriter(stream,fieldnames=fields)
            writer.writeheader()
            writer.writerows(flat)
        with (self.folder/"mesh_passes.csv").open("w",newline="") as stream:
            out=csv.writer(stream)
            out.writerow(["seq","family","label","axis","pass","tetrahedra","free_edges","peak_complex_change"])
            for row in rows:
                for axis in ("history","vertical_history"):
                    for i,step in enumerate(row.get("adaptation",{}).get(axis,[])):
                        out.writerow([row["seq"],row["family"],row["label"],"XY" if axis=="history" else "Z",
                                      i if axis=="history" else i+1,step["tetrahedra"],step["free_edges"],
                                      step.get("peak_complex_change")])
        page=Path(__file__).with_name("history.html").read_text(encoding="utf8")
        data=encode(rows).replace("<","\\u003c")
        (self.folder/"index.html").write_text(page.replace("__HISTORY__",data),encoding="utf8")
        return len(rows)


def capture(log,family,label,path,f,s,reference=None,metadata=None,**extra):
    evidence=path.read_bytes()
    record=dict(family=family,label=label,artifact=path.as_posix(),sha256=fingerprint(evidence),
                origin="backfill",status="complete",**extra)
    if metadata:
        record.update(origin="recorded",**{k:metadata[k] for k in ("started","finished","seconds","revision")})
        record["provenance"]=metadata
        if record["sha256"]!=metadata["result_sha256"]:
            raise ValueError(f"Result changed since solve: {path}")
    net=None
    if reference:
        name,pin=reference
        if fingerprint(name.read_bytes())!=pin:
            raise ValueError(f"Changed VNA input: {name}")
        record["vna_sha256"]=pin
        net=rf.Network(str(name))
    record.update(score(f,s,net))
    log.store(record,evidence)


def native(log,family,label,path,reference=None,metadata=None):
    if not path.exists() and not metadata:
        return
    r=read(path)
    f=np.array(r["frequency_hz"])
    mesh=r["mesh"]
    audit=r.get("adaptive_mesh",{})
    def add(row,title,**extra):
        s=np.array(row["s_real"])+1j*np.array(row["s_imag"])
        if r.get("z0_ohm")!=50 or s.shape!=(len(f),2,2):
            raise ValueError("Unexpected native port configuration")
        capture(log,family,title,path,f,s[:,:,0],reference,metadata,inputs=r["inputs"],
                tetrahedra=row.get("tetrahedra",mesh["tetrahedra"]),
                free_edges=row.get("free_edges",mesh["free_edges"]),**extra)
    add(r,label,residual=r["max_relative_residual"],adaptation=audit,
        er=r["dielectrics"][1]["er"],port=r["inputs"].get("port_mode","auto"))
    if "vertical_check" in audit:
        add(audit["vertical_check"],label+" / double Z")


def collect(log,root):
    t=root/"teray"
    hashes=read(Path(__file__).with_name("teray_hashes.json"))
    def vna(label):
        return t/(label+".s2p"),hashes["MEAS_RESULT/"+label+".s2p"]
    group="10 GHz board / native"
    for suffix,name in [("","Initial"),("_refined","Refined baseline")]:
        native(log,group,name,t/f"filter4_result{suffix}.json",vna("10GBPF"))
    for path in sorted(t.glob("experiments/*/run.json")):
        meta=read(path)
        if meta["status"]=="running":
            continue
        if meta["status"]=="failed":
            log.store(dict(family=group,label=meta["case"],origin="recorded",**meta),path.read_bytes())
            continue
        if meta["measurement_sha256"]!=vna("10GBPF")[1]:
            raise ValueError("VNA hash mismatch")
        label={"lower":"Dk -5%","higher":"Dk +5%","ports":"Quasi-TEM ports","repeat":"Repeat"}[meta["case"]]
        native(log,group,label,path.parent/"result.json",vna("10GBPF"),meta)
    for label in ("LPF1","LPF2"):
        for suffix,port in [("native","Single feed"),("quasi","Quasi-TEM ports")]:
            native(log,label,port,t/f"{label}_{suffix}.json",vna(label))
    for pitch in (.09,.075):
        path=t/f"fdtd_{pitch}_0"/"response.npz"
        if path.exists():
            with np.load(path) as r:
                capture(log,"10 GHz board / openEMS",f"{pitch} mm",path,r["f"],r["s"],vna("10GBPF"),
                        inputs=read(path.parent/"model.json"))
    for pitch in (.95,.75):
        for key,name in [("summary","Initial"),("adaptive","Adaptive XY"),("slabs","Adaptive XYZ")]:
            native(log,"Reduced resonators",f"{pitch} mm / {name}",t/f"screen_{pitch}"/f"{key}.json")
    a=root/"aisler"
    for suffix,name in [("","Static"),("dispersive","Dispersion"),("dispersive_rails","Dispersion + rails")]:
        for sub,ref,family in [("",MEASURED,"SMA fixture"),("line_control",CONTROL,"Line control")]:
            path=a/suffix/sub/"summary.json"
            if not path.exists():
                continue
            r=read(path)
            sim=a/suffix/("line.s2p" if sub else "hybrid.s2p")
            if fingerprint(sim.read_bytes())!=r["sha256"][0]:
                raise ValueError(f"Changed prediction: {sim}")
            n=rf.Network(str(sim))
            capture(log,family,name,path,n.f,n.s[:,:,0],(a/Path(ref).name,PINS[ref]),inputs=r["inputs"])
    for pitch in (.24,.16,.12):
        native(log,"SMA matching section",f"{pitch} mm",a/f"matching_{pitch}.json")
    native(log,"Native SMA section","Finite foil",a/"native.json")


def refresh(root=Path("runs")):
    log=History(root/"history")
    try:
        collect(log,root)
        # Serialize exports when several independent experiments finish together.
        log.db.execute("begin immediate")
        count=log.export()
        log.db.commit()
        return count
    finally:
        log.db.close()


if __name__=="__main__":
    print(refresh(),"records in runs/history/index.html")
