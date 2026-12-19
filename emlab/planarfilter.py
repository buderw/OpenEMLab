"""Stepped-impedance microstrip filter synthesis and rectangular copper export."""
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
import sexpdata as sx
import skrf as rf
from . import report
from .boardedit import _blank,_row

C=299792458.


def _network(z,angle,scale,ref):
    a,d=np.ones((2,len(scale)),complex)
    b,c=np.zeros_like([a,d])
    for impedance,phase in zip(z,angle):
        co=np.cos(phase*scale)
        si=1j*np.sin(phase*scale)
        a,b,c,d=(a*co+b*si/impedance,a*si*impedance+b*co,
                 c*co+d*si/impedance,c*si*impedance+d*co)
    den=a+b/ref+c*ref+d
    return (a+b/ref-c*ref-d)/den,2/den,(-a+b/ref-c*ref+d)/den


def _board(sections,h,foil,er):
    margin=5*h
    length=sum(s["length_mm"] for s in sections)
    width=max(s["width_mm"] for s in sections)+2*margin
    root=_blank(dict(size_mm=[length+2*margin,width],foil_mm=[foil,foil],
                    dielectrics=[dict(thickness_mm=h,er=er,tan_delta=0)],nets=["RF","GND"]))
    x=margin
    top=[]
    bottom=[]
    for section in sections:
        end=x+section["length_mm"]
        half=section["width_mm"]/2
        top.extend([(x,width/2+half),(end,width/2+half)])
        bottom.extend([(x,width/2-half),(end,width/2-half)])
        x=end
    edge=h/2
    plane=[(edge,edge),(x+margin-edge,edge),(x+margin-edge,width-edge),(edge,width-edge)]
    for net,name,layer,points in [(1,"RF","F.Cu",top+bottom[::-1]),(2,"GND","B.Cu",plane)]:
        pts=_row("pts",*[_row("xy",round(u,6),round(v,6)) for u,v in points])
        root.append(_row("zone",_row("net",net),_row("net_name",name),_row("layer",layer),
                         _row("hatch",sx.Symbol("edge"),.5),
                         _row("connect_pads",_row("clearance",.1)),_row("min_thickness",.01),
                         _row("fill",sx.Symbol("yes"),_row("thermal_gap",.1),_row("thermal_bridge_width",.1)),
                         _row("polygon",pts),_row("filled_polygon",_row("layer",layer),pts)))
    return sx.dumps(root)


def solve(spec,out=None):
    order=spec["order"]
    if type(order)!=int or not 2<=order<=11:
        raise ValueError("Use order 2 through 11")
    ref,lo,hi,fc,h,t,er,minimum,maximum=[spec[key] for key in
        ("reference_ohm","low_ohm","high_ohm","cutoff_hz","height_mm","foil_mm","er","min_width_mm","max_width_mm")]
    if (any(type(x) not in (int,float) for x in (ref,lo,hi,fc,h,t,er,minimum,maximum))
            or not 1<=lo<ref<hi<=500 or not 1e6<=fc<=1e11 or not .01<=h<=10
            or not .001<=t<=.3*h or not 1<=er<=20 or not max(.02,.01*h)<=minimum<maximum<=100*h):
        raise ValueError("Check impedance ordering, frequency, stack and fabrication limits")
    line=rf.media.MLine()

    def material(w):
        return line.analyse_quasi_static(er,w,h,t,"hammerstadjensen")[:2]

    widths=[]
    for target in (hi,lo):
        if not material(maximum)[0]<=target<=material(minimum)[0]:
            raise ValueError("Target impedance unreachable within width limits")
        widths.append(float(brentq(lambda w: material(w)[0]-target,minimum,maximum)))
    z=np.resize([hi,lo],order)
    g=2*np.sin((2*np.arange(order)+1)*np.pi/(2*order))
    angles=g*np.where(z==hi,ref/z,z/ref)
    # Set the first half-power crossing of the distributed cascade to cutoff.
    trial=np.linspace(0,3,3001)
    def residual(scale):
        return abs(_network(z,angles,scale,ref)[1])**2-.5
    hits=np.flatnonzero(residual(trial)<=0)
    if not len(hits):
        raise ValueError("Insufficient impedance contrast for a half-power crossing")
    idx=hits[0]
    factor=brentq(lambda u: residual(np.array([u]))[0],trial[idx-1],trial[idx])
    angles*=factor
    if max(angles)>=np.pi/2:
        raise ValueError("Increase the impedance contrast to keep sections below quarter wave")
    sections=[]
    for i,phase in enumerate(angles):
        w=widths[i%2]
        impedance,eff=material(w)
        length=float(phase*C*1000/(2*np.pi*fc*np.sqrt(eff)))
        if length<.02:
            raise ValueError("Section below 20 micrometers")
        sections.append(dict(width_mm=w,length_mm=length,impedance_ohm=float(impedance),
                             effective_er=float(eff),phase_rad=float(phase)))
    scale=np.linspace(0,4,801)
    s11,s21,s22=_network(z,angles,scale,ref)
    warnings=["Lossless quasi-static Hammerstad-Jensen microstrip. Excludes step capacitance, launches, finite-plane effects and radiation.",
              "Approximate Butterworth prototype with half-power retuning. Check the stopband for spurious transmission."]
    if any(s["width_mm"]>s["length_mm"] for s in sections):
        warnings.append("Wide short sections. Verify with a field solver.")
    length=sum(s["length_mm"] for s in sections)
    result=dict(headline=f"{length:.4g} mm stepped filter",length_mm=length,sections=sections,
                length_factor=float(factor),cutoff_loss_dB=float(-20*np.log10(abs(s21[200]))),
                power_error=float(max(abs(abs(s11)**2+abs(s21)**2-1))),warnings=warnings,assumptions=spec)
    if out:
        out=Path(out)
        out.mkdir(parents=True,exist_ok=True)
        (out/"filter.kicad_pcb").write_text(_board(sections,h,t,er),encoding="utf8")
        with (out/"filter.s2p").open("w",encoding="ascii") as stream:
            stream.write(f"# Hz S RI R {ref}\n")
            for f,r,v,q in zip(scale*fc,s11,s21,s22):
                print(f,r.real,r.imag,v.real,v.imag,v.real,v.imag,q.real,q.imag,file=stream)
        report.render(out/"report.html","Stepped microstrip filter",result,[
            dict(name="Scattering magnitude",x=scale*fc,xunit="Hz",yunit="dB",
                 lines={label:20*np.log10(np.maximum(abs(y),1e-9)) for label,y in [("S11",s11),("S21",s21)]})])
    return result
