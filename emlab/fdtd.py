"""One-dimensional normal-incidence Yee solver with vacuum ports."""
from pathlib import Path
import csv
import json
import numpy as np
from scipy.constants import c, physical_constants

from . import report

Z0=physical_constants["characteristic impedance of vacuum"][0]


def _num(x,minimum=0.):
    if type(x) not in (int,float) or not np.isfinite(x) or x<minimum:
        raise ValueError("Invalid nonnegative material or sweep parameter")
    return float(x)


def _pos(x):
    if _num(x)==0:
        raise ValueError("Expected a positive scale")
    return float(x)


def _stack(spec,dx,dt,stop):
    layers=spec["layers"]
    if not isinstance(layers,list) or not 1<=len(layers)<=100:
        raise ValueError("Use 1..100 layers or sheets")
    pad=spec.get("air_cells",24)
    if type(pad)!=int or not 4<=pad<=512:
        raise ValueError("Use 4..512 air cells per side")
    cursor=pad
    sheets=[]
    media=[]
    info=[]
    slow=1.
    warnings=[]
    for i,layer in enumerate(layers):
        if not isinstance(layer,dict):
            raise ValueError("Expected a layer object")
        name=layer.get("name",f"Layer {i+1}")
        start=cursor
        if "sheet_ohm" in layer:
            if set(layer)-{"name","sheet_ohm"}:
                raise ValueError("Resistive sheets take only sheet_ohm and name")
            sheets.append((cursor,_pos(layer["sheet_ohm"])))
        else:
            if set(layer)-{"name","er","mr","sigma_S_m","thickness_mm","debye"}:
                raise ValueError("Unsupported layer setting")
            cells=_pos(layer["thickness_mm"])/(dx*1000)
            if cells>8192 or cells<.999999 or abs(round(cells)-cells)>1e-7:
                raise ValueError("Layer thickness must be a whole number of cells, up to 8192")
            cursor+=round(cells)
            er=_num(layer.get("er",1),1)
            mr=_num(layer.get("mr",1),1)
            sigma=_num(layer.get("sigma_S_m",0))
            delta=0.
            tau=dt
            if "debye" in layer:
                pole=layer["debye"]
                delta=_pos(pole["delta_er"])
                tau=_pos(pole["tau_ps"])*1e-12
                if tau<5*dt:
                    warnings.append(f"Layer {i+1} needs finer time sampling to resolve relaxation.")
            slow=max(slow,np.sqrt((er+delta)*mr))
            if sigma and np.sqrt(c/(np.pi*stop*Z0*mr*sigma))<4*dx:
                warnings.append(f"Layer {i+1} has fewer than four cells per good-conductor skin depth. Refine dx.")
            media.append((slice(start,cursor),er,mr,sigma,delta,tau))
        info.append(dict(name=name,start_mm=(start-pad)*dx*1000,end_mm=(cursor-pad)*dx*1000))
    edges=cursor+pad
    if edges>8192:
        raise ValueError("Limit the full domain to 8192 cells")
    if c/(stop*slow*dx)<20:
        raise ValueError("Use at least 20 cells per wavelength at the highest analyzed frequency")
    eps=np.ones(edges)
    mu=np.ones(edges)
    conduct=np.zeros(edges)
    relax=np.zeros(edges)
    memory=np.zeros(edges)
    for s,er,mr,sigma,delta,tau in media:
        eps[s]=er
        mu[s]=mr
        conduct[s]=sigma*Z0*dx/2
        relax[s]=delta*dt/(2*tau+dt)
        memory[s]=(2*tau-dt)/(2*tau+dt)
    def average(x):
        return (x[:-1]+x[1:])/2
    damping=average(conduct)
    for pos,rs in sheets:
        damping[pos-1]+=Z0/(2*rs)
    # At an interface each adjacent half-cell keeps its own Debye pole.
    b=np.stack([relax[:-1],relax[1:]])/2
    a=np.stack([memory[:-1],memory[1:]])
    den=average(eps)+damping+b.sum(axis=0)
    old=(average(eps)-damping-b.sum(axis=0))/den
    return pad,cursor,1/mu,old,1/den,a,b,info,warnings


def _march(steps,left,right,inv_mu,old,inv_den,a,b,pulse,frames):
    e=np.zeros(len(inv_mu)+1)
    h=np.zeros(len(inv_mu))
    p=np.zeros_like(b)
    dispersive=bool(b.any())
    front=np.zeros(steps)
    back=np.zeros(steps)
    snaps=[]
    peak=tail=0.
    for j in range(steps):
        front[j],back[j]=e[left],e[right]
        h+=(e[:-1]-e[1:])*inv_mu
        if j in frames:
            snaps.append((j,e.copy(),h.copy()/Z0))
        peak=max(peak,float(np.max(abs(e))))
        if j>=steps*.95:
            tail=max(tail,float(np.max(abs(e))))
        # Courant one in vacuum. The left edge injects a right-going wave
        # while copying the returning wave including the source correction.
        outgoing=e[-2]
        incoming=e[1]+pulse[j+1]-(pulse[j-1] if j else 0.)
        center=e[1:-1]
        rhs=h[:-1]-h[1:]
        if dispersive:
            rhs+=((1-a)*p).sum(axis=0)
        updated=old*center+inv_den*rhs
        if dispersive:
            p=a*p+b*(updated+center)
        center[:]=updated
        e[0]=incoming
        e[-1]=outgoing
    if not np.isfinite(e).all():
        raise ValueError("Nonfinite field solution. Check material values and grid.")
    return front,back,snaps,tail/peak


def _csv(path,columns):
    with path.open("w",encoding="utf8",newline="") as fh:
        writer=csv.writer(fh)
        writer.writerow(columns)
        writer.writerows(zip(*columns.values()))


def _viewer(path,x,snaps,dt,info):
    frames=[[round(j*dt*1e12,4),np.round(e,8).tolist()] for j,e,h in snaps]
    data=json.dumps(dict(x=x.tolist(),frames=frames,edges=[row["start_mm"] for row in info]+[info[-1]["end_mm"]]),allow_nan=False,separators=(",",":"))
    block="""<section><h3>Electric field along the stack</h3>
    <canvas id="fieldGrid"></canvas><button id="playGrid">Play</button>
    <input type="range" id="fieldIndex" min="0" value="0" aria-label="Field sample" style="width:60%">
    <output id="fieldTime"></output><small style="color:#395471">Distance in mm from the front face. Gold marks layer interfaces. Air is included at both ends.</small></section>"""
    script="""<script>
    (()=>{
      const data=DATA,frames=data.frames,x=data.x;
      const canvas=document.getElementById("fieldGrid"),index=document.getElementById("fieldIndex"),
            play=document.getElementById("playGrid"),label=document.getElementById("fieldTime");
      index.max=frames.length-1;
      let peak=0,timer=null;
      index.value=0;
      let strongest=0;
      for(let i=0;i<frames.length;i++){
        const size=Math.max(...frames[i][1].map(Math.abs));
        if(size>strongest){index.value=i;strongest=size}
      }
      peak=strongest;
      function draw(){
        const [t,e]=frames[Number(index.value)],w=canvas.width=960,h=canvas.height=290;
        const ctx=canvas.getContext("2d");
        for(const edge of data.edges){
          const px=72+853*(edge-x[0])/(x.at(-1)-x[0]);
          ctx.fillStyle="#d88f32";ctx.fillRect(px,14,2,238);
        }
        ctx.font="15px system-ui";ctx.fillStyle="#203751";ctx.strokeStyle="#aac1d1";ctx.lineWidth=1;
        for(let i=0;i<=4;i++){
          const y=20+i*57;
          ctx.beginPath();ctx.moveTo(72,y);ctx.lineTo(925,y);ctx.stroke();
          ctx.fillText((peak*(1-i/2)).toPrecision(3),4,y+4);
          ctx.fillText((x[0]+(x.at(-1)-x[0])*i/4).toFixed(2),54+i*213,275);
        }
        ctx.beginPath();ctx.strokeStyle="#05756e";ctx.lineWidth=2;
        e.forEach((v,i)=>ctx.lineTo(72+853*i/(e.length-1),134-114*v/(peak||1)));
        ctx.stroke();label.textContent=t+" ps | E (V/m)";
      }
      function stop(){clearInterval(timer);timer=null;play.textContent="Play"}
      play.onclick=()=>{if(timer)return stop();play.textContent="Pause";
        timer=setInterval(()=>{index.value=(Number(index.value)+1)%frames.length;draw()},75)};
      index.oninput=()=>{stop();draw()};draw();
    })();
    </script>""".replace("DATA",data)
    text=path.read_text(encoding="utf8").replace("<main>",block+"<main>").replace("</html>",script+"</html>")
    path.write_text(text,encoding="utf8")


def solve(spec,out=None):
    dx=_pos(spec["dx_mm"])*1e-3
    dt=dx/c
    start=_pos(spec["start_hz"])
    stop=_pos(spec["stop_hz"])
    if start>=stop:
        raise ValueError("Expected increasing frequency limits")
    left,right,inv_mu,old,inv_den,a,b,info,warnings=_stack(spec,dx,dt,stop)
    width=.28/stop
    steps=int(np.ceil(_pos(spec["duration_ns"])*1e-9/dt))
    if steps>120000 or steps*len(inv_mu)>6e7 or steps<right+16*width/dt:
        raise ValueError("Choose duration long enough to capture the pulse, within 120000 steps and 60 million cell updates")
    t=np.arange(steps+1)*dt
    pulse=_pos(spec.get("amplitude_V_m",1.))*np.exp(-.5*((t-7*width)/width)**2)
    pulse[0]=0.
    frames=spec.get("frames",100)
    if type(frames)!=int or not 2<=frames<=300 or frames*len(inv_mu)>500000:
        raise ValueError("Use 2..300 frames and at most 500000 recorded field samples")
    indices=set(np.linspace(0,steps-1,frames,dtype=int))
    front,back,snaps,tail=_march(steps,left,right,inv_mu,old,inv_den,a,b,pulse,indices)
    incident=np.zeros(steps)
    incident[left:]=pulse[:steps-left]
    reflected=front-incident
    f=np.fft.rfftfreq(steps,dt)
    use=(f>=start)&(f<=stop)
    if use.sum()<2:
        raise ValueError("Increase the duration to resolve at least two spectral bins in band")
    f=f[use]
    ref=np.fft.rfft(incident)[use]
    r=np.fft.rfft(reflected)[use]/ref
    s=np.fft.rfft(back)[use]/ref
    loss=1-abs(r)**2-abs(s)**2
    shielding=-20*np.log10(np.maximum(abs(s),1e-15))
    if tail>1e-4:
        warnings.append("Significant field remains in the last 5% of the record. Increase duration before interpreting spectra.")
    if min(loss)<-1e-4:
        warnings.append("Sampled power exceeds incident power. Check truncation and discretization.")
    warnings.append("Normal incidence with infinite transverse extent. Verify the grid, record length and dynamic range.")
    summary=dict(time_steps=steps,time_step_ps=dt*1e12,frequency_spacing_hz=float(f[1]-f[0]),
        min_shielding_dB=float(min(shielding)),max_transmission=float(max(abs(s))),
        max_reflection=float(max(abs(r))),tail_field_ratio=tail,frames=len(snaps),
        layers=info,assumptions=spec,warnings=warnings)
    if out is not None:
        out=Path(out)
        out.mkdir(exist_ok=True,parents=True)
        _csv(out/"sweep.csv",dict(frequency_Hz=f,r_real=r.real,r_imag=r.imag,t_real=s.real,t_imag=s.imag,
            shielding_dB=shielding,absorbed_fraction=loss))
        _csv(out/"transient.csv",dict(time_s=t[:-1],incident_V_m=incident,reflected_V_m=reflected,transmitted_V_m=back))
        x=(np.arange(len(inv_mu)+1)-left)*dx*1000
        with (out/"fields.csv").open("w",newline="",encoding="utf8") as fh:
            writer=csv.writer(fh)
            writer.writerow(["time_s","x_mm","E_V_m","H_half_step_A_m"])
            for j,e,h in snaps:
                writer.writerows(zip([j*dt]*len(e),x,e,[*h,""]))
        charts=[
          dict(name="Port fields",x=t[:-1]*1e9,xunit="ns",yunit="V/m",
               lines=dict(incident=incident,reflected=reflected,transmitted=back)),
          dict(name="Shielding effectiveness",x=f/1e9,xunit="GHz",yunit="dB",lines=dict(shielding=shielding)),
          dict(name="Power fractions",x=f/1e9,xunit="GHz",yunit="fraction",
               lines=dict(transmitted=abs(s)**2,reflected=abs(r)**2,absorbed=loss))]
        report.render(out/"report.html","Plane wave through layered media",summary,charts)
        _viewer(out/"report.html",x,snaps,dt,info)
    return summary
