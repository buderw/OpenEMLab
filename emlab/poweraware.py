"""Periodic switching loads, exact harmonic RLC solves and supply-aware DQ eyes."""
from pathlib import Path
import csv
import numpy as np
from scipy.signal import max_len_seq

from . import timing, pdn, eye, report


def _positive(value):
    return pdn._number(value,"setting")


def _nonnegative(value):
    return pdn._number(value,"setting",zero=True)


def _bits(path,order):
    if "pattern" in path:
        if "seed" in path:
            raise ValueError("Select either a binary pattern or a PRBS seed.")
        text=path["pattern"]
        if not isinstance(text,str) or set(text)!={"0","1"} or not 2<=len(text)<=1024:
            raise ValueError("Use a 2..1024-bit pattern containing both levels.")
        return np.array(list(text),float)
    seed=path.get("seed","1"*order)
    if not isinstance(seed,str) or len(seed)!=order or "1" not in seed or set(seed)-{"0","1"}:
        raise ValueError("Supply a nonzero binary seed of length prbs_order.")
    return max_len_seq(order,state=np.array(list(seed),int))[0].astype(float)


def _loads(spec,bits,t,ui,spui,ports):
    """Charge-normalized periodic Gaussian pulses centered at each switching boundary."""
    n=len(t)
    dt=ui/spui
    power=spec["tx_port"]
    sigma=_positive(spec["pulse_sigma_ps"])
    if sigma<2*dt or sigma>ui:
        raise ValueError("Use pulse sigma between two time steps and one UI.")
    kernel=np.exp(-.5*(np.minimum(t,n*dt-t)/sigma)**2)
    kernel/=kernel.sum()*dt
    charge=np.zeros((n,len(ports)))
    for name,path in spec["data"].items():
        state=bits[name]
        steps=state-np.roll(state,1)
        rise=_nonnegative(path.get("rise_pC",spec["rise_pC"]))
        fall=_nonnegative(path.get("fall_pC",spec["fall_pC"]))
        charge[::spui,ports.index(power)]+=np.where(steps>0,rise,np.where(steps<0,fall,0))
    loads=np.fft.irfft(np.fft.rfft(charge,axis=0)*np.fft.rfft(kernel)[:,None],n=n,axis=0)
    for load in spec.get("current_profiles",[]):
        profile=np.asarray(load["pwl_ps_A"],float)
        if (profile.ndim!=2 or profile.shape[1]!=2 or len(profile)<2 or
            not np.isfinite(profile).all() or np.any(np.diff(profile[:,0])<=0) or profile[0,0]!=0 or
            not np.isclose(profile[-1,0],n*dt) or profile[0,1]!=profile[-1,1] or np.any(profile[:,1]<0)):
            raise ValueError("Specify a nonnegative, continuous periodic PWL current covering one pattern.")
        loads[:,ports.index(load["port"])]+=np.interp(t,*profile.T)
    return loads


def _solve_rails(spec,loads,dt):
    """Use the PDN incidence matrices to solve all driven ports simultaneously."""
    b,p,(r,l,inv_c)=pdn._matrices(spec)
    n,branches=b.shape
    f=np.fft.rfftfreq(len(loads),dt*1e-12)
    if (n+branches)**3*len(f)>3e9 or n*len(f)>3_000_000:
        raise ValueError("Reduce PDN size or pattern length.")
    current=np.fft.rfft(loads,axis=0,norm="forward")
    rhs=-(current@p.T)
    voltage=np.empty_like(current)
    residual=0.
    # At DC remove series capacitors. Retain zero-voltage inductive shorts.
    for i in [0,*range(1,len(f),256)]:
        j=1 if i==0 else min(i+256,len(f))
        keep=(inv_c==0) if i==0 else np.ones(branches,bool)
        incidence=b[:,keep]
        size=n+incidence.shape[1]
        a=np.zeros((j-i,size,size),complex)
        a[:,:n,n:]=incidence
        a[:,n:,:n]=incidence.T
        k=np.arange(n,size)
        jw=2j*np.pi*f[i:j,None]
        a[:,k,k]=-r[keep] if i==0 else -(r+jw*l+inv_c/jw)
        y=np.zeros((j-i,size,1),complex)
        y[:,:n,0]=rhs[i:j]
        try:
            x=np.linalg.solve(a,y)
        except np.linalg.LinAlgError as exc:
            raise ValueError("Singular PDN. Check DC return paths and ideal loops.") from exc
        residual=max(residual,float(abs((a@x-y)[:,:n]).max()))
        voltage[i:j]=x[:,:n,0]@p
    if not np.isfinite(voltage).all():
        raise ValueError("Invalid rail response.")
    return np.fft.irfft(voltage,n=len(loads),axis=0,norm="forward"),f,voltage,current,residual


def _transfer(path,f,ui,warnings,cache):
    if set(path)-{"seed","pattern","rise_pC","fall_pC","file","mode","order","delay_ps","z0_ohm","reverse","source_ohm","load_ohm"}:
        raise ValueError("Unexpected DQ settings.")
    if path.get("mode","positive") not in ("positive","negative"):
        raise ValueError("Power-aware analysis expects a single-ended DQ path.")
    hz,h,offset=timing.transfer(dict(path,mode=path.get("mode","positive")),cache)
    if not np.isfinite(offset):
        raise ValueError("Nonfinite propagation delay.")
    delay=offset*1e-12
    if hz is None:
        return np.exp(-2j*np.pi*f*delay)
    if hz[0]!=0 or abs(h[0].imag)>1e-7 or hz[-1]<.5e12/ui:
        raise ValueError("Require a real DC point and coverage through Nyquist.")
    if hz[-1]<2.5e12/ui:
        warnings.add("Limited signal bandwidth below five times data Nyquist.")
    phase=np.unwrap(np.angle(h))
    if np.max(abs(np.diff(phase)))>.8*np.pi:
        warnings.add("Check signal phase sampling for delay ambiguity.")
    count=max(2,int(np.searchsorted(hz,.5e12/ui,side="right")))
    bulk=-np.polyfit(hz[:count],phase[:count],1)[0]/(2*np.pi)
    corrected=np.interp(f,hz,h*np.exp(2j*np.pi*hz*bulk),right=0j)
    return corrected*np.exp(-2j*np.pi*f*(bulk+delay))


def _sample(wave,bits,center,dt,spui,mask):
    steps=np.arange(-spui,spui+1)
    loc=center/dt+np.arange(len(bits))[:,None]*spui+steps
    k=np.floor(loc).astype(int)
    traces=wave[k%len(wave)]*(1-(loc-k))+wave[(k+1)%len(wave)]*(loc-k)
    result,_=eye.mask(mask,steps*dt,traces,bits)
    high=traces[bits==1].min(axis=0)
    low=traces[bits==0].max(axis=0)
    result["height_at_sample_mV"]=float(high[spui]-low[spui])
    result["margin_mV"]=result.pop("min_vertical_margin")
    return result,high,low


def solve(spec,out=None):
    ui=1e6/_positive(spec["rate_mtps"])
    spui=spec.get("samples_per_ui",64)
    order=spec.get("prbs_order",7)
    if type(spui)!=int or not 32<=spui<=256 or type(order)!=int or not 3<=order<=10:
        raise ValueError("Use 32..256 samples per UI and PRBS order 3..10.")
    network=spec["pdn"]
    if set(network)!={"ports","branches"} or not 1<=len(network["ports"])<=16 or len(network["branches"])>80:
        raise ValueError("Supply RLC branches and at most 16 explicit ports.")
    ports=[p["name"] for p in network["ports"]]
    tx,rx,ground=[ports.index(spec[key]) for key in ("tx_port","rx_port","return_port")]
    a,b,c=[network["ports"][i] for i in (tx,rx,ground)]
    if c["positive"]!=a["negative"] or c["negative"]!=b["negative"]:
        raise ValueError("Return port must measure TX ground relative to RX ground.")
    if not 1<=len(spec["data"])<=32:
        raise ValueError("Use 1..32 DQ paths.")
    bits={name:_bits(path,order) for name,path in spec["data"].items()}
    if len(set(map(len,bits.values())))!=1:
        raise ValueError("All switching patterns must have the same period.")
    dt=ui/spui
    n=len(next(iter(bits.values())))*spui
    t=np.arange(n)*dt
    loads=_loads(spec,bits,t,ui,spui,ports)
    dv,f,vhat,ihat,residual=_solve_rails(network,loads,dt)
    nominal=_positive(spec["supply_V"])
    if np.min(nominal+dv[:,[tx,rx]])<=0:
        raise ValueError("Supply collapsed. Check current, impedance and bandwidth.")
    rise=_positive(spec["rise_ps"])
    warnings={"Linear feed-forward coupling with prescribed switching charges, ideal strobe, and half-supply receiver reference. No driver feedback or protocol compliance.",
              "RLC branches apply through the full sampled bandwidth. The signal channel is truncated above its last frequency."}
    cache={}
    strobe,est=timing.response(spec["strobe"],np.array([1,0]),ui,rise,spui,warnings,cache)
    center=timing.crossing(strobe,est,dt,spui)+ui/2+float(spec.get("training_ps",0))
    if not np.isfinite(center):
        raise ValueError("Nonfinite sample time.")
    threshold=_positive(spec["threshold_mV"])
    mask=dict(left_ps=-_positive(spec["setup_ps"]),right_ps=_positive(spec["hold_ps"]),low=-threshold,high=threshold)
    rows={}
    charts=[]
    for name,path in spec["data"].items():
        source,_=timing.response(dict(delay_ps=0),bits[name],ui,rise,spui,warnings,cache)
        gain=_transfer(path,f,ui,warnings,cache)
        quiet=source*nominal/2
        perturb=(source+1)*.5*dv[:,tx]+dv[:,ground]
        lines={}
        rows[name]={}
        for state,drive,reference in (("quiet",quiet,0),("switching",quiet+perturb,.5*dv[:,rx])):
            wave=(np.fft.irfft(np.fft.rfft(drive)*gain,n=n)-reference)*1000
            stats,high,low=_sample(wave,bits[name],center,dt,spui,mask)
            rows[name][state]=stats
            lines[state+" high"]=high
            lines[state+" low"]=low
        charts.append(dict(name=name+" eye relative to local Vref",x=np.arange(-spui,spui+1)*dt,
            xunit="ps",yunit="mV",lines=lines,mask=dict(time_ps=[mask["left_ps"],mask["right_ps"]],
                low=[-threshold]*2,high=[threshold]*2)))
    def failures(state):
        return sum(not r[state]["passed"] for r in rows.values())
    result=dict(peak_tx_droop_mV=float(-dv[:,tx].min()*1000),
                peak_ground_shift_mV=float(abs(dv[:,ground]).max()*1000),
                quiet_failures=failures("quiet"),switching_failures=failures("switching"),
                worst_margin_mV=min(r["switching"]["margin_mV"] for r in rows.values()),
                kcl_residual_A=residual,pattern_ps=n*dt,sample_ps=center,port_order=ports,
                signals=rows,warnings=sorted(warnings),assumptions=spec)
    if out is not None:
        out=Path(out)
        out.mkdir(exist_ok=True,parents=True)
        scalar=np.full(len(f),2.)
        scalar[0]=1
        if n%2==0:
            scalar[-1]=1
        time={"time_ps":t}
        freq={"frequency_Hz":f}
        for i in range(len(ports)):
            time[f"sink_{i+1}_A"]=loads[:,i]
            time[f"delta_{i+1}_V"]=dv[:,i]
            freq[f"sink_peak_{i+1}_A"]=abs(ihat[:,i])*scalar
            freq[f"delta_peak_{i+1}_V"]=abs(vhat[:,i])*scalar
        for file,data in (("transient.csv",time),("sweep.csv",freq)):
            with (out/file).open("w",newline="",encoding="utf8") as stream:
                writer=csv.writer(stream)
                writer.writerow(data)
                writer.writerows(zip(*data.values()))
        charts.insert(0,dict(name="Shared power and return",x=t,xunit="ps",yunit="mV",
            lines={"TX rail":dv[:,tx]*1000,"RX rail":dv[:,rx]*1000,"return shift":dv[:,ground]*1000}))
        charts.insert(1,dict(name="Switching current",x=t,xunit="ps",yunit="A",
            lines={name:loads[:,i] for i,name in enumerate(ports) if np.max(loads[:,i])>1e-15} or {"idle":loads[:,0]}))
        charts.insert(2,dict(name="Rail spectrum",x=f*1e-9,xunit="GHz",yunit="mV",
            lines={"TX":abs(vhat[:,tx])*scalar*1000,"RX":abs(vhat[:,rx])*scalar*1000}))
        report.render(out/"report.html","Power-aware memory timing",result,charts)
    return result
