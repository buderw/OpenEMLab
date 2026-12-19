"""Compact junctions and shared heatsinks coupled directly to thermal FEM nodes."""
import csv
import math

import numpy as np
from scipy.sparse import block_diag, coo_matrix

from .board import _positive


def _check(obj, keys):
    if not isinstance(obj,dict) or set(obj)-set(keys):
        raise ValueError(f"Expected only {keys}")


def _resistance(item):
    """Uniform TIM conduction plus optional contact resistance."""
    _check(item,["thickness_mm","area_mm2","conductivity_W_mK","contact_K_W"])
    t = _positive(item.get("thickness_mm"),"TIM thickness")
    a = _positive(item.get("area_mm2"),"TIM area")
    k = _positive(item.get("conductivity_W_mK"),"TIM conductivity")
    contact = item.get("contact_K_W",0)
    if type(contact) not in (int,float) or not math.isfinite(contact) or contact<0:
        raise ValueError("Invalid TIM contact resistance")
    return 1000*t/(a*k)+contact


def cooler(sink):
    """Return a compact thermal conductance to a specified reservoir."""
    _check(sink,["ambient_K_W","plate_fins","cold_plate","capacity_J_K"])
    if len(set(sink)&{"ambient_K_W","plate_fins","cold_plate"}) != 1:
        raise ValueError("Use exactly one sink model.")
    if "ambient_K_W" in sink:
        return dict(model="fixed",conductance_W_K=1/_positive(sink["ambient_K_W"],"ambient_K_W"))
    if "cold_plate" in sink:
        p=sink["cold_plate"]
        _check(p,["ua_W_K","flow_kg_s","specific_heat_J_kgK","inlet_C"])
        rate=_positive(p.get("flow_kg_s"),"flow_kg_s")*_positive(p.get("specific_heat_J_kgK"),"specific heat")
        inlet=p.get("inlet_C")
        if type(inlet) not in (int,float) or not math.isfinite(inlet) or inlet<=-273.15:
            raise ValueError("Supply a valid cold plate inlet_C")
        ua=_positive(p.get("ua_W_K"),"ua_W_K")
        return dict(model="cold_plate",conductance_W_K=-rate*math.expm1(-ua/rate),
                    inlet_C=inlet,capacity_rate_W_K=rate)
    p=sink["plate_fins"]
    _check(p,["width_mm","depth_mm","height_mm","thickness_mm","count","h_W_m2K","conductivity_W_mK"])
    width,depth,height,t=[_positive(p.get(k),k)*1e-3 for k in
                          ("width_mm","depth_mm","height_mm","thickness_mm")]
    count=p.get("count")
    if type(count) is not int or count<1 or count*t>=width:
        raise ValueError("Use separated fins within the base width.")
    h=_positive(p.get("h_W_m2K"),"fin film coefficient")
    k=_positive(p.get("conductivity_W_mK"),"fin conductivity")
    # Straight thin fins, corrected length for tip convection. Narrow edges omitted.
    length=height+t/2
    x=length*math.sqrt(2*h/(k*t))
    efficiency=math.tanh(x)/x
    area=(width-count*t)*depth+2*count*length*depth*efficiency
    return dict(model="plate_fins",fin_efficiency=efficiency,effective_area_m2=area,conductance_W_K=h*area)


class Links:
    def __init__(self,settings,domain,n):
        self.n = n
        self.devices = settings.get("packages",{})
        self.sinks = settings.get("heatsinks",{})
        if not isinstance(self.devices,dict) or not isinstance(self.sinks,dict):
            raise ValueError("Use named packages and heatsinks.")
        self.loads = {} if domain is None else domain["loads"]
        if set(self.devices)-set(self.loads):
            raise ValueError("Each package must reference a component source.")
        if any(not isinstance(k,str) or not k.strip() for k in self.sinks):
            raise ValueError("Each sink needs a name.")
        self.nodes = {name:n+i for i,name in enumerate(self.devices)}
        self.coolers = {name:n+len(self.nodes)+i for i,name in enumerate(self.sinks)}
        self.count = len(self.nodes)+len(self.coolers)
        self.capacity = np.zeros(self.count)
        self.rejection = np.zeros(self.count)
        self.source = np.zeros(n+self.count)
        self.sink_data = {}
        self.offset = np.zeros(self.count)
        self.paths = {}
        self.edges = []
        for name,(ids,weights,watts) in self.loads.items():
            if name not in self.nodes:
                self.source[ids] += weights*watts
                continue
            device = self.devices[name]
            _check(device,["board_K_W","case_K_W","sink","tim","capacity_J_K","limit_C"])
            j = self.nodes[name]
            self.source[j] = watts
            r = _positive(device.get("board_K_W"),"board_K_W")
            self.edges.append((j,ids,weights/r))
            if "limit_C" in device:
                limit=device["limit_C"]
                if type(limit) not in (int,float) or not math.isfinite(limit) or limit<=-273.15:
                    raise ValueError("Invalid junction limit.")
            if {"sink","case_K_W","tim"} & set(device):
                sink = device.get("sink")
                if sink not in self.coolers:
                    raise ValueError("Provide a known sink for each case path.")
                case = _positive(device.get("case_K_W"),"case_K_W")
                tim = _resistance(device.get("tim"))
                self.paths[name] = (sink,case,tim)
                self.edges.append((j,np.array([self.coolers[sink]]),np.array([1/(case+tim)])))
        if set(self.sinks)!={v[0] for v in self.paths.values()}:
            raise ValueError("Unused heatsink.")
        for name,sink in self.sinks.items():
            data=self.sink_data[name]=cooler(sink)
            i=self.coolers[name]-n
            self.rejection[i]=data["conductance_W_K"]
            if "inlet_C" in data:
                self.offset[i]=self.rejection[i]*(data["inlet_C"]-float(settings["ambient_C"]))
        for group,index in ((self.devices,self.nodes),(self.sinks,self.coolers)):
            for name,row in group.items():
                if "transient" in settings or "capacity_J_K" in row:
                    self.capacity[index[name]-n] = _positive(row.get("capacity_J_K"),"capacity_J_K")

    def extend(self, matrix):
        if not self.count:
            return matrix
        size=self.n+self.count
        i=np.concatenate([np.full(len(ids),j) for j,ids,_ in self.edges])
        k=np.concatenate([ids for _,ids,_ in self.edges])
        g=np.concatenate([weight for _,_,weight in self.edges])
        edges=coo_matrix((np.r_[g,g,-g,-g],(np.r_[i,k,i,k],np.r_[i,k,k,i])),shape=(size,size))
        return block_diag((matrix,coo_matrix((self.count,self.count))),format="csr")+edges.tocsr()

    def summarize(self, result, rise, ambient):
        if not self.count:
            return
        result["heatsinks"]={}
        for name,j in self.coolers.items():
            q=float(rise[j]*self.rejection[j-self.n]-self.offset[j-self.n])
            data=result["heatsinks"][name]=dict(self.sink_data[name],temperature_C=float(ambient+rise[j]),
                                                rejected_W=q)
            if "inlet_C" in data:
                data["outlet_C"]=data["inlet_C"]+q/data["capacity_rate_W_K"]
        for name,j in self.nodes.items():
            entry=result["components"][name]
            device=self.devices[name]
            t=float(ambient+rise[j])
            entry.update(junction_C=t,to_board_W=(t-entry["mean_C"])/device["board_K_W"])
            if "limit_C" in device:
                entry["margin_C"]=device["limit_C"]-t
            if name in self.paths:
                sink,case,tim=self.paths[name]
                q=float((rise[j]-rise[self.coolers[sink]])/(case+tim))
                entry.update(case_C=t-q*case,to_sink_W=q,tim_K_W=tim,sink=sink)
        result["junction_peak_C"]=max(result["components"][k]["junction_C"] for k in self.nodes)


def export(out, summary, history, loads):
    from . import report
    components=summary["components"]
    with (out/"thermal_terminals.csv").open("w",newline="",encoding="utf8") as stream:
        writer=csv.writer(stream)
        writer.writerow(["name","laminate_node_zero_based","area_weight"])
        for name,(ids,weights,_) in loads.items():
            label="'"+name if name.lstrip().startswith(("=","+","-","@")) else name
            writer.writerows((label,i,w) for i,w in zip(ids,weights))
    fields=["name","side","area_mm2","node_count","power_W","mean_C","peak_C",
            "junction_C","case_C","margin_C","to_board_W","sink","to_sink_W","tim_K_W"]
    with (out/"components.csv").open("w",newline="",encoding="utf8") as stream:
        writer=csv.DictWriter(stream,fieldnames=fields,extrasaction="ignore")
        writer.writeheader()
        for name,item in components.items():
            row=dict(summary["footprints"][name],**item,name=name)
            for key in ("name","sink"):
                if row.get(key,"").lstrip().startswith(("=","+","-","@")):
                    row[key]="'"+row[key]
            writer.writerow(row)
    if history:
        curves={"Board peak":[r[1] for r in history]}
        for label,key in (("Junction ","junction_history_C"),("Sink ","sink_history_C")):
            curves.update({label+k:v for k,v in summary.get(key,{}).items()})
        stats={key:summary[key] for key in ("end_time_s","end_peak_C","steady_peak_C","total_heat_W",
               "junction_peak_C","components","heatsinks","energy") if key in summary}
        charts=[]
        names=list(curves)
        for i in range(0,len(names),6):
            charts.append(dict(name="Temperature from ambient start",x=[r[0] for r in history],
                               xunit="s",yunit="°C",lines={k:curves[k] for k in names[i:i+6]}))
        report.render(out/"temperatures.html","Thermal transient",stats,charts)
