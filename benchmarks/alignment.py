"""Check the frozen backplane parameters above the original benchmark band."""
import json
from pathlib import Path

import numpy as np

from emlab.__main__ import arguments,run as cli_run
from emlab import linefit, network, report, twoline
from .backplane import fetch


def run(out):
    out.mkdir(parents=True,exist_ok=True)
    fetch(Path("runs/te_measured"))
    spec=json.loads(Path("examples/twoline.json").read_text())
    cli_run(arguments(["twoline","examples/twoline.json","-o",str(out)]))
    base=json.loads((out/"summary.json").read_text())
    fit=base["endpoint_fit"]
    lo,hi=spec["band_hz"]
    stop=25e9

    def read(key):
        row=spec[key]
        freq,s,z=network.read(row["file"],row["order"])
        use=(freq>=lo)&(freq<=stop)
        return freq[use],(network.T@s[use]@network.T.T)[:,:2,:2],z

    f,a,z=read("short")
    fb,b,zb=read("long")
    fh,h,zh=read("holdout")
    if not (np.array_equal(f,fb) and np.array_equal(f,fh) and z==zb==zh and f[-1]==stop):
        raise ValueError("Need matching endpoint and holdout measurements through 25 GHz.")
    length=base["length_difference_mm"]*1e-3
    gamma,_,_=twoline.extract(f,a,b,length,spec["effective_er_estimate"])
    weight=(spec["holdout"]["length_mm"]-spec["short"]["length_mm"])*1e-3/length
    yp=twoline.interpolate(a,b,gamma*length,weight)[:,1,0]
    phase=yp*h[:,1,0].conj()
    delay=base["delay_calibration"]["delay_ps"]*1e-12
    test=f>hi
    replay=dict(fit["model"],length_mm=base["length_difference_mm"],frequency_hz=f.tolist())
    (out/"calibrated_pair.json").write_text(json.dumps(replay,indent=2,allow_nan=False),encoding="utf8")
    result=dict(samples=int(test.sum()),lower_exclusive_hz=hi,stop_hz=stop,
                frozen_model=fit["model"],delay_ps=base['delay_calibration']['delay_ps'],
                notes="Endpoint propagation uses the field model. Delay correction uses earlier middle-channel measurements.")
    data={"Extracted":gamma}
    for name,model in (("Nominal",spec["pair"]),("Calibrated",fit["model"])):
        data[name]=linefit.simulate(model,f,1.)[0]
    charts=[]
    for label,unit,convert in (
            ("Attenuation","dB/cm",lambda g:g.real*.2/np.log(10)),
            ("Phase delay","ps/mm",lambda g:g.imag*1e9/(2*np.pi*f))):
        lines={k:convert(v)[test] for k,v in data.items()}
        for k in ("Nominal","Calibrated"):
            result[k+" "+label+" MAE "+unit]=float(np.mean(abs(lines[k]-lines["Extracted"])))
        charts.append(dict(name=label,x=f[test]/1e9,xunit="GHz",yunit=unit,lines=lines))
    errors={"Raw":np.angle(phase[test],deg=True),
            "Delay adjusted":np.angle(phase[test]*np.exp(-2j*np.pi*f[test]*delay),deg=True)}
    for k,v in errors.items():
        result[k+" phase MAE deg"]=float(abs(v).mean())
    charts.append(dict(name="Middle channel phase error",x=f[test]/1e9,
                       xunit="GHz",yunit="degrees",lines=errors))
    report.render(out/"extension.html","Backplane check above 20 GHz",result,charts)
    (out/"extension.json").write_text(json.dumps(result,indent=2,allow_nan=False),encoding="utf8")
    return result


if __name__=="__main__":
    print(json.dumps(run(Path("runs/alignment")),indent=2))
