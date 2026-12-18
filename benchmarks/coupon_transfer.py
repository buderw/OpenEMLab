"""Check transfer of a material fit between two published scikit-rf campaigns."""
import hashlib
import json
from pathlib import Path
from urllib.request import urlopen

import numpy as np
import skrf as rf

from emlab import mtrl, report, twoline

BASE = ("https://raw.githubusercontent.com/scikit-rf/scikit-rf/"
        "82a99a22158343eaf7e26f2a4b460dc3e46ac19f/doc/source/examples/networktheory/")
FILES = {
    "MSL100.s2p": "fc894669ab6f673d54da9260f25675ceb8c73e35c46731f7f1e30ebdbafce062",
    "MSL200.s2p": "aa86657c89e622c797f7ab602d4e63b3d44207b4f3c53d87ccea26d0130910e4",
    "P1-MSL_Thru_100-P2.s2p": "d6cde91d1abc82e8e00d636548e3d437ad7172964bae269fed87f308340213c4",
    "P1-MSL_Thru_200-P2.s2p": "a8c54021cf07de643908e3c2516cccdcce8daad6414c9a8035b489ee149cd414",
}


def measured(root, names):
    traces=[]
    for name in names:
        p=root/name
        url=BASE+("tdr_measurement_vs_simulation/measurement/" if name.startswith("P1") else "")+name
        if p.exists():
            data=p.read_bytes()
        else:
            with urlopen(url,timeout=30) as response:
                data=response.read(2000000)
        if hashlib.sha256(data).hexdigest()!=FILES[name]:
            raise ValueError("Check cached or upstream file "+name)
        if not p.exists():
            with p.open("xb") as stream:
                stream.write(data)
        traces.append(rf.Network(str(p)))
    a,b=traces
    if not np.array_equal(a.f,b.f) or not np.allclose(a.z0,b.z0):
        raise ValueError("Inconsistent reference or sample grid.")
    g,sep,_=twoline.extract(a.f,a.s,b.s,.1,3.3)
    return a.f,g,sep


def run(out):
    out.mkdir(parents=True,exist_ok=True)
    model=dict(height_mm=1.55,thickness_mm=.05,er=4.4,tan_delta=.02,dielectric_model="wideband",
               reference_hz=1e9,rho_ohm_m=1.724e-8,cells_per_height=16,dispersion="complex_kirschning")
    f,train,sep=measured(out,list(FILES)[:2])
    # Thin the training grid uniformly for repeated FEM evaluations.
    fitted=mtrl.fit_material(model,3.,f[::10],train[::10],[5e8,3e9])
    results=dict(source=BASE,fit=fitted,
                 scope="Fit 2017 lines at 0.5–3 GHz. Change only the substrate height for 2018. Different builds may have different material properties. Identical launches assumed within each pair.")
    charts=[]
    for label,height in [("2017",1.55),("2018",1.5)]:
        if label=="2018":
            f,train,sep=measured(out,list(FILES)[2:])
        use=f>3e9
        values={"Extracted":train}
        for key,cfg in [("Nominal",model),("Transferred fit",fitted)]:
            values[key]=mtrl.line(dict(cfg,height_mm=height),3.,f)[0]
        summary=results[label]=dict(height_mm=height,points_above_3GHz=int(use.sum()),
                                    weak_root_separation_count=int((sep<.05).sum()))
        for title,unit,conv in [("Attenuation","dB/cm",lambda v:v.real*.2/np.log(10)),
                                ("Phase delay","ps/mm",lambda v:v.imag*1e9/(2*np.pi*f))]:
            lines={k:conv(v) for k,v in values.items()}
            summary[title+" MAE above 3 GHz "+unit]={k:float(abs(y-lines["Extracted"])[use].mean())
                                                     for k,y in lines.items() if k!="Extracted"}
            charts.append(dict(name=label+" "+title,x=f/1e9,xunit="GHz",yunit=unit,lines=lines))
    report.render(out/"report.html","FR-4 microstrip · transfer between campaigns",results,charts)
    (out/"summary.json").write_text(json.dumps(results,indent=2,allow_nan=False),encoding="utf8")
    return results


if __name__=="__main__":
    print(json.dumps(run(Path("runs/coupon_transfer")),indent=2))
