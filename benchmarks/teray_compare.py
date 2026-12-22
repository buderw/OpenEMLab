"""Compare four-layer board-edge models to the raw VNA at exact common frequencies."""
import csv
import json
from pathlib import Path

import numpy as np
import skrf as rf

from emlab import report


def common(grid,target):
    idx=np.searchsorted(grid,target)
    if np.any(idx==len(grid)) or not np.array_equal(grid[idx],target):
        raise ValueError("No exact frequency match")
    return idx


def db(v):
    return 20*np.log10(np.maximum(1e-15,abs(v)))


def waves(folder,f,drive,cut=None):
    def spectrum(kind,port):
        t,v=np.loadtxt(folder/f"port_{kind}_{port}",comments="%").T
        if cut is not None:
            v=v[t<=cut]
            t=t[:len(v)]
        return np.exp(-2j*np.pi*np.outer(f,t))@v
    u,i=(np.column_stack([spectrum(kind,j) for j in (1,2)]) for kind in ("ut","it"))
    return (u-50*i)/(u+50*i)[:,drive,None]


def load(root,pitch,drive):
    folder=root/f"fdtd_{pitch}_{drive}"
    meta=json.loads((folder/"model.json").read_text())
    with np.load(folder/"response.npz") as r:
        f,s=r["f"],r["s"]
    if meta["drive"]!=drive or meta["pitch"]!=pitch or s.shape!=(len(f),2) or not np.isfinite(s).all():
        raise ValueError("Unexpected FDTD response")
    if not np.allclose(waves(folder,f,drive),s,atol=1e-8,rtol=0):
        raise ValueError("Complex wave reconstruction failed")
    duration=float(np.loadtxt(folder/"port_ut_1",comments="%")[-1,0])
    truncated=waves(folder,f,drive,.8*duration)
    return f,s,dict(duration_ns=duration*1e9,grid=meta["grid"],
                    peak_change_last_20_percent=float(abs(s-truncated).max()))


def summarize(f,t,reference):
    measured=db(reference)
    peak=int(measured.argmax())
    window=measured>=measured[peak]-3
    sim=db(t)
    best=int(sim.argmax())
    return dict(best_sample_GHz=float(f[best]/1e9),best_sample_dB=float(sim[best]),
                at_best_measured_sample_dB=float(sim[peak]),
                measured_passband_samples=int(window.sum()),
                measured_passband_max_error_dB=float(abs(sim-measured)[window].max()))


def run(root=Path("runs/teray"),fine=True,refined=True):
    vna=rf.Network(str(root/"10GBPF.s2p"))
    f,a,left=load(root,.09,0)
    other,b,right=load(root,.09,1)
    if not np.array_equal(f,other):
        raise ValueError("Inconsistent FDTD grids")
    s=np.stack([a,b],axis=2)
    rf.Network(f=f,s=s,z0=50).write_touchstone(str(root/"openems4.s2p"),form="ri")
    reference=vna.s[common(vna.f,f)]
    stats=dict(scope="Diagnostic only. PCB-edge simulation versus unshifted VNA. No connector model.",
               coarse_forward=left,coarse_reverse=right,
               peak_reciprocity_difference=float(abs(s[:,0,1]-s[:,1,0]).max()),
               peak_singular_value=float(np.linalg.norm(s,2,axis=(1,2)).max()),
               limitations=["Coarse FDTD reached 16000 steps before -50 dB decay.",
                 "Nominal Dk/Df and assumed lower stack. PEC sheets, no mask, texture or connector bodies.",
                 "FDTD uses solid via posts, simplified ground artwork and constant conductivity dielectric loss.",
                 "Finite-element samples are sparse and do not resolve the passband."])
    spectra={"VNA":reference[:,:,0],"openEMS":a}
    if fine:
        grid,c,stats["fine_forward"]=load(root,.075,0)
        if not np.array_equal(grid,f):
            raise ValueError("Unexpected fine grid")
        spectra["openEMS fine"]=c
        short=waves(root/"fdtd_0.075_0",f,0,left["duration_ns"]*1e-9+1e-12)
        stats["matched_duration_S21_difference"]=float(abs(short[:,1]-a[:,1]).max())
        stats["fine_S21_longer_run_change"]=float(abs(short[:,1]-c[:,1]).max())
    stats["broadband"]={label:summarize(f,values[:,1],reference[:,1,0]) for label,values in spectra.items()}
    charts=[]
    for i in (1,0):
        charts.append(dict(name=f"S{i+1}1 broadband",x=f/1e9,xunit="GHz",yunit="dB",
                           lines={label:db(values[:,i]) for label,values in spectra.items()}))
    for i in (0,1):
        charts.append(dict(name=f"S{i+1}2 reverse",x=f/1e9,xunit="GHz",yunit="dB",
                           lines={"VNA":db(reference[:,i,1]),"openEMS":db(b[:,i])}))
    native=rf.Network(str(root/"native4.s2p"))
    idx=common(f,native.f)
    samples={label:values[idx] for label,values in spectra.items()}
    samples["Native"]=native.s[:,:,0]
    if refined:
        second=rf.Network(str(root/"native4_refined.s2p"))
        if not np.array_equal(second.f,native.f):
            raise ValueError("Native frequency grid mismatch")
        samples["Native refined"]=second.s[:,:,0]
        stats["native_peak_complex_change"]=float(abs(native.s-second.s).max())
    stats["shared_samples"]={label:summarize(native.f,values[:,1],samples["VNA"][:,1])
                             for label,values in samples.items()}
    for i in (1,0):
        charts.append(dict(name=f"S{i+1}1 at native samples",x=native.f/1e9,xunit="GHz",yunit="dB",
                           lines={label:db(values[:,i]) for label,values in samples.items()}))
    with (root/"board_comparison.csv").open("w",newline="") as stream:
        writer=csv.writer(stream)
        writer.writerow(["frequency_Hz",*[f"{label}_S21_dB" for label in samples]])
        writer.writerows(zip(native.f,*[db(values[:,1]) for values in samples.values()]))
    (root/"board_comparison.json").write_text(json.dumps(stats,indent=2,allow_nan=False))
    report.render(root/"board_comparison.html","Four-layer bandpass filter | measurement and simulation",stats,charts)
    return stats


if __name__=="__main__":
    print(run()["shared_samples"])
