"""Score independent stepped-line and shunt-stub measurements."""
import hashlib
from pathlib import Path
from urllib.request import urlopen

import numpy as np
import skrf as rf

from benchmarks.coupon_transfer import BASE, FILES
from emlab import bankio, mtrl

PINS = {
    **{k:v for k,v in FILES.items() if k.startswith("P1")},
    "P1-MSL_Short_50.s1p":"9b01d43b66e2c52924926da124971af4a1bc87006914e930e86eb20cbd18095b",
    "P2-MSL_Short_50.s1p":"26915352698acffc9d912494f46e9a0337285586926bd0440e31038eabece5e7",
    "P1-MSL_Stepped_140-P2.s2p":"32f46906525a48971a2776d31602a73cbff81fdfa37c79c411de2250da494a58",
}
MODEL = dict(height_mm=1.5,thickness_mm=.05,er=4.4,tan_delta=.02,dielectric_model="wideband",
             reference_hz=1e9,rho_ohm_m=1.724e-8,cells_per_height=16,dispersion="complex_kirschning")


def standards(root,fetch=False):
    for name,digest in PINS.items():
        path=root/name
        if fetch and not path.exists():
            root.mkdir(parents=True,exist_ok=True)
            with urlopen(BASE+"tdr_measurement_vs_simulation/measurement/"+name,timeout=30) as response:
                data=response.read(2000000)
            if hashlib.sha256(data).hexdigest()!=digest:
                raise ValueError("Upstream file changed "+name)
            with path.open("xb") as stream:
                stream.write(data)
        if hashlib.sha256(path.read_bytes()).hexdigest()!=digest:
            raise ValueError("Cache changed "+name)
        n=rf.Network(str(path))
        if not np.allclose(n.f,np.arange(1,10001)*1e6,rtol=0,atol=1e-5) or not np.allclose(n.z0,50):
            raise ValueError("Unexpected frequency grid or reference")
        yield n[99::10]


def predict(model,f):
    _,ref,_=mtrl.line(model,3.,f)
    def section(width):
        g,z,_=mtrl.line(model,width,f)
        r,t=mtrl.step(g,z/ref,.020)
        return np.stack([r,t,t,r],axis=1).reshape(-1,2,2)
    return bankio.cascade(section(8.),section(1.),bus=True)


def stepped(root,fetch=False):
    thru,line,p1,p2,dut=standards(root,fetch)
    # Each reflect standard ends at the centre of the 100 mm thru.
    trl=rf.calibration.NISTMultilineTRL([thru,rf.network.two_port_reflect(p1,p2),line],
                                        [-1],[0.,.100],er_est=3.3)
    f=thru.f
    g=trl.gamma
    sep=abs(np.sin(.1*g.imag))
    train=(sep>=.1)&(np.arange(len(f))%5==0)
    fit=mtrl.fit_material(MODEL,3.,f[train],g[train],[5e8,3e9])
    calibrated=trl.apply_cal(dut).s
    sigma=np.linalg.norm(calibrated,ord=2,axis=(1,2))
    return f,calibrated,{"nominal":predict(MODEL,f),"line fit":predict(fit,f)},dict(
        fit=fit,weak_separation=int((sep<.1).sum()),sha256=PINS,
        raw_peak_sigma=float(np.linalg.norm(dut.s,ord=2,axis=(1,2)).max()),
        calibrated_nonpassive=int((sigma>1.000001).sum()),
        well_separated_peak_sigma=float(sigma[sep>=.1].max()))


def stub_s11(g,z,left,right,branch,short):
    """Matched 50 ohm receiver, ideal tee. All lengths in metres."""
    a,b,c=[np.tanh(g*l) for l in (left,right,branch)]
    y=(z+50*b)/(50+z*b)+(1/c if short else c)  # normalized admittance
    return (z*(1+y*a)-50*(y+a))/(z*(1+y*a)+50*(y+a))


def stub(root,name):
    folder=Path(root)/("stub_"+name)
    copper,=(folder/"fab").glob("*F_Cu.gbr")
    paths=[folder/"vna.csv",folder/"fab/stackup.json",copper]
    digest=hashlib.sha256(b"".join(p.read_bytes().replace(b"\r\n",b"\n") for p in paths)).hexdigest()
    if digest!={"short":"168db87f47c82709e4f4e026789bf8bf3ba747228f9fbee3bc8c050120381fe5",
                "long":"548a99955b5bf5339ae5c0e385fa0c378f80e9278f92220320780899f298239d"}[name]:
        raise ValueError("Stub geometry or measurements changed")
    data=np.loadtxt(paths[0],skiprows=1,delimiter=",")
    mhz,r,i=data[(data[:,0]>=200)&(data[:,0]<=4000),:3].T
    f=mhz*1e6
    model=dict(MODEL,height_mm=.12,er=4.18,thickness_mm=.035)
    g,z,_=mtrl.line(model,.185,f)
    tee,branch=((109.9,1.985+np.sqrt(2)*1.115+4.809) if name=="short" else
                (109.8,1.985+np.sqrt(2)*1.007499+128.424001-110.7925))
    lengths=np.array([tee-100.8,137-tee,branch])*1e-3
    return f,r+1j*i,{k:stub_s11(g,z,*lengths,k=="grounded") for k in ("open","grounded")},dict(
        lengths_m=lengths.tolist(),sha256=digest,model=model)
