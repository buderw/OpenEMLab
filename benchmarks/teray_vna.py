"""Stage and validate the three published TerayTech layout and measurement pairs."""
import hashlib
import json
from pathlib import Path
from urllib.request import urlopen
from zipfile import ZipFile

import numpy as np
import skrf as rf

from emlab import report

REV="1ae960799e0048960539dba38e34655237a50236"
BASE="https://raw.githubusercontent.com/TerayTech/microstrip_filters/"+REV+"/"
CASES=[("10GBPF","10GHz_BPF","10GHz_BPF"),("LPF1","FILTERS","5G_LPF"),("LPF2","FILTERS2","8G_LPF")]


def checked(root,name,digest):
    path=root/Path(name).name
    if path.exists():
        data=path.read_bytes()
    else:
        with urlopen(BASE+name,timeout=30) as response:
            data=response.read(4_000_000)
    if hashlib.sha256(data).hexdigest()!=digest:
        raise ValueError("Changed benchmark input "+name)
    if not path.exists():
        with path.open("xb") as stream:
            stream.write(data)
    return path


def inspect(root,label,layout,archive):
    pcb=root/(layout+".PcbDoc")
    if not pcb.read_bytes().startswith(bytes.fromhex("d0cf11e0a1b11ae1")):
        raise ValueError("Expected compound Altium document")
    with ZipFile(root/("GERBER_"+archive+".zip")) as z:
        members=[Path(p).name for p in z.namelist()]
        if z.testzip() or any(members.count(layout+"."+ext)!=1 for ext in ("GTL","G1","G2","GBL")):
            raise ValueError("Incomplete or mismatched fabrication layers")
    path=root/(label+".s2p")
    n=rf.Network(str(path))
    if (n.s.shape!=(2001,2,2) or not np.array_equal(n.f,np.linspace(1e7,18e9,2001))
            or not np.all(n.z0==50) or not np.isfinite(n.s).all()):
        raise ValueError("Unexpected VNA data")
    peak=int(n.s_db[:,1,0].argmax())
    result=dict(layout=pcb.name,measurement=path.name,archive=archive,points=len(n.f),
                peak_S21_dB=float(n.s_db[peak,1,0]),peak_Hz=float(n.f[peak]),
                max_singular_value=float(np.linalg.norm(n.s,2,axis=(1,2)).max()),
                peak_reciprocity_difference=float(abs(n.s[:,0,1]-n.s[:,1,0]).max()))
    charts=[dict(name=label+" measured "+title,x=n.f/1e9,xunit="GHz",yunit="dB",
                 lines={"S"+str(i+1)+str(j+1):n.s_db[:,i,j] for i,j in pairs})
            for title,pairs in [("transmission",[(1,0),(0,1)]),("reflection",[(0,0),(1,1)])]]
    return result,charts


def run(root=Path("runs/teray")):
    root.mkdir(exist_ok=True,parents=True)
    hashes=json.loads(Path(__file__).with_name("teray_hashes.json").read_text())
    for name,digest in hashes.items():
        checked(root,name,digest)
    summary=dict(revision=REV,sha256=hashes,warnings=[
        "Measured data only. No simulated traces or correlation scores.",
        "As-built laminate loss, drill geometry and calibration planes need confirmation."])
    charts=[]
    for case in CASES:
        summary[case[0]],plots=inspect(root,*case)
        charts.extend(plots)
    (root/"summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False))
    report.render(root/"report.html","TerayTech · measured filter responses",summary,charts)
    return summary


if __name__=="__main__":
    data=run()
    for name,*_ in CASES:
        print(name,data[name])
