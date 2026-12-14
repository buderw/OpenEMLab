"""Static I/V IBIS output subset and lumped RC transition screening."""
import csv
from pathlib import Path
import re
import numpy as np
from scipy.optimize import brentq
from . import report
from .board import Board,_positive


def number(s):
    match=re.fullmatch(r"([+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?)([TGMkmunpf]?)(?:[AVFs]|ohm)?",s)
    if not match:
        raise ValueError("Expected a numeric IBIS value, including all selected corners.")
    scales={"":1,"T":1e12,"G":1e9,"M":1e6,"k":1e3,"m":1e-3,"u":1e-6,"n":1e-9,"p":1e-12,"f":1e-15}
    x=float(match[1])*scales[match[2]]
    if not np.isfinite(x):
        raise ValueError("Nonfinite IBIS data.")
    return x


def parse(path):
    pins={}
    models={}
    section=None
    component=None
    model=None
    ended=False
    for line in Path(path).read_text(encoding="utf-8-sig").splitlines():
        line=line.partition("|")[0].strip()
        if not line:
            continue
        if ended:
            raise ValueError("Unexpected data after [End].")
        if line.startswith("["):
            keyword,sep,line=line[1:].partition("]")
            section=" ".join(keyword.lower().replace("_"," ").split())
            line=line.strip()
            if not sep:
                raise ValueError("Unclosed IBIS keyword.")
            if section=="end":
                ended=True
                continue
            if section=="component":
                if component or not line:
                    raise ValueError("Use a single named component.")
                component=line
            elif section=="model":
                if not line or line in models:
                    raise ValueError("Duplicate or unnamed model.")
                models[line]=model={}
            elif section=="voltage range":
                if model is None or "supply" in model:
                    raise ValueError("Expected one voltage range per model.")
                model["supply"]=line.split()
            elif section in ("pullup","pulldown"):
                if model is None or section in model:
                    raise ValueError("Expected one pullup and pulldown per model.")
                model[section]=[]
            elif section not in ("ibis ver","file name","file rev","date","notes","source","copyright",
                                 "disclaimer","manufacturer","pin","package","ramp"):
                raise ValueError("Unsupported IBIS keyword ["+keyword+"]")
            continue
        row=line.replace("="," ").split()
        if section=="pin":
            if len(row)<3 or row[0] in pins:
                raise ValueError("Malformed or duplicate pin.")
            pins[row[0]]=row[1:3]
        elif section=="model":
            key=row[0].lower()
            if key not in ("model_type","c_comp","polarity","vinl","vinh"):
                raise ValueError("Unsupported model field "+key)
            model[key]=row[1:]
        elif section in ("pullup","pulldown"):
            if len(row)!=4:
                raise ValueError("Use voltage and three current columns.")
            model[section].append(row)
    if not ended or not component or not pins or not models:
        raise ValueError("Need a complete IBIS component, pins, output model and [End].")
    return component,pins,models


def match_pins(spec,pins):
    if "board" not in spec:
        return {}
    board=Board(spec)
    board.build(set(board.inventory()["named_nets"]))
    prefix=spec["reference"]+"."
    mapped={}
    for pad,(key,_) in board.contacts.items():
        if not pad.startswith(prefix):
            continue
        pin=pad[len(prefix):]
        if pin not in pins:
            raise ValueError("Missing IBIS pin "+pad)
        signal,model=pins[pin]
        mapped[pin]=dict(net=key[0],signal=signal,model=model)
    if not mapped:
        raise ValueError("No matching named SMD pads.")
    return mapped


def simulate(model,index,spec):
    if model["model_type"][0].lower()!="output" or model.get("polarity",["non-inverting"])[0].lower()!="non-inverting":
        raise ValueError("Only non-inverting Output buffers are supported.")
    def column(row):
        if len(row)<=index:
            raise ValueError("Missing requested corner.")
        return number(row[index])
    supply=column(model["supply"])
    cap=column(model["c_comp"])+_positive(spec["load_pF"],"load_pF")*1e-12
    resistance=_positive(spec["load_ohm"],"load_ohm")
    bias=float(spec.get("bias_fraction",.5))
    if not 0<=bias<=1 or cap<=0 or supply<=0:
        raise ValueError("Invalid bias, capacitance or supply.")
    def iv(name):
        data=model[name]
        x=np.array([number(row[0]) for row in data])
        y=np.array([column(row[1:]) for row in data])
        if len(x)<2 or np.any(np.diff(x)<=0) or x[0]>0 or x[-1]<supply:
            raise ValueError("I/V data must increase in voltage and cover the supply.")
        slope=np.diff(y) if name=="pulldown" else -np.diff(y)
        if np.any(slope<0):
            raise ValueError("This screening model requires monotone output characteristics.")
        return lambda u:np.interp(u,x,y)
    down,up=iv("pulldown"),iv("pullup")
    def current(v,w):
        return (1-w)*down(v)+w*up(supply-v)+(v-bias*supply)/resistance
    lo,hi=[brentq(current,0,supply,args=(w,)) for w in (0,1)]
    if hi<=lo:
        raise ValueError("Driver has no positive swing.")
    duration=_positive(spec["duration_ps"],"duration_ps")
    count=spec.get("steps",500)
    if type(count)!=int or not 20<=count<=5000:
        raise ValueError("Use 20..5000 steps.")
    t=np.linspace(0,duration,count+1)
    results=dict(supply_V=supply,low_V=lo,high_V=hi,swing_V=hi-lo)
    curves={}
    for name,initial in (("rise",lo),("fall",hi)):
        edge=_positive(spec[name+"_ps"],name+"_ps")
        v=[initial]
        for time in t[1:]:
            w=min(1,time/edge)
            if name=="fall":
                w=1-w
            v.append(brentq(lambda u:current(u,w)+cap*(u-v[-1])/(t[1]*1e-12),0,supply))
        curves[name]=np.asarray(v)
        fraction=(curves[name]-lo)/(hi-lo)
        if name=="fall":
            fraction=1-fraction
        if fraction[-1]<.9:
            raise ValueError("Lengthen duration_ps to observe the transition.")
        a,b=np.interp([.1,.9],fraction,t)
        results[name+"_10_90_ps"]=float(b-a)
    return t,results,curves


def solve(spec,out=None):
    component,pins,models=parse(spec["file"])
    mapped=match_pins(spec,pins)
    pin=str(spec["pin"])
    if pin not in pins or (mapped and pin not in mapped):
        raise ValueError("Selected pin is absent.")
    selected=pins[pin][1]
    if selected not in models:
        raise ValueError("Select an output pin with an explicit model.")
    result=dict(component=component,pin=pin,model=selected,mapping=mapped,corners={},
                warnings=["Static I/V blend with user-defined edge times and lumped RC loading. Package parasitics, IBIS ramp data, clamps and transmission lines are excluded."])
    lines={"rise":{},"fall":{}}
    corners=spec.get("corners",["typ","min","max"])
    if not corners or len(set(corners))!=len(corners):
        raise ValueError("Specify distinct corners.")
    for label in corners:
        index=["typ","min","max"].index(label)
        t,metrics,curves=simulate(models[selected],index,spec)
        result["corners"][label]=metrics
        for k,v in curves.items():
            lines[k][label]=v
    result["min_swing_V"]=min(v["swing_V"] for v in result["corners"].values())
    if out is not None:
        charts=[dict(name=k.title()+" at load",x=t,xunit="ps",yunit="V",lines=values) for k,values in lines.items()]
        report.render(Path(out)/"report.html","IBIS output screening",result,charts)
        with (Path(out)/"transient.csv").open("w",newline="") as stream:
            w=csv.writer(stream)
            w.writerow(["time_ps",*[k+"_"+v+"_V" for k in lines for v in corners]])
            w.writerows(zip(t,*(a for values in lines.values() for a in values.values())))
    return result
