"""One-pass route screening for the pinned Antmicro LPDDR5 testbed."""
import argparse
import hashlib
from collections import defaultdict
import csv
import json
from pathlib import Path
import re
import numpy as np
from emlab import bundle, report
from emlab.board import Board, _arc_geometry, _get, _items, _reference, _value, _xy
from emlab.routes import _dielectric


def signal(net):
    if net in ("/LPDDR5/~{RESET}", "/SODIMM/~{RESET}"):
        return "RESET"
    match=re.fullmatch(r"/(?:LPDDR5/LPDDR5|SODIMM/LPDDR5_IN)_([AB]\.\w+)",net)
    return match[1] if match else None


def graph(board,geometry=None):
    nodes={}
    traces=defaultdict(list)
    ports=defaultdict(list)
    vias=defaultdict(int)
    parts=defaultdict(list)
    pads=defaultdict(list)
    spans=defaultdict(list)
    for name,((net,layer),shape) in board.contacts.items():
        key=signal(net)
        if key:
            pads[net,layer].append((name,shape.buffer(.0001)))
            if name.startswith(("U1.","J1.")):
                ports[key].append(name)

    for via in board.barrels:
        if signal(via.net):
            for layer in via.land_layers:
                pads[via.net,layer].append((via.name,via.bore.buffer((via.pad_diameters_mm[layer]-via.drill)/2)))

    def node(net,layer,point):
        import shapely as sh
        for name,shape in pads[net,layer]:
            if shape.covers(sh.Point(point)):
                return name
        return net,layer,tuple(round(x,5) for x in point)

    def root(n):
        while n in nodes:
            n=nodes[n]
        return n

    def join(a,b):
        if root(a)!=root(b):
            nodes[root(a)]=root(b)

    for via in board.barrels:
        key=signal(via.net)
        if key:
            vias[key]+=1
            for layer in via.layers:
                join(node(via.net,layer,via.center),via.name)
    for kind in ("segment","arc"):
        for item in _items(board.root,kind):
            net=board.net(item)
            key=signal(net)
            if not key:
                continue
            layer=str(_value(item,"layer"))
            a,b=[_xy(item,k) for k in ("start","end")]
            length=float(np.linalg.norm(np.subtract(a,b)))
            if kind=="arc":
                _,_,_,radius,angle=_arc_geometry(item)
                length=radius*abs(angle)
            i,j=node(net,layer,a),node(net,layer,b)
            if length<.001:
                join(i,j)
            else:
                spans[key].append((a,b) if kind=='segment' else None)
                traces[key].append((i,j,length,layer,float(_value(item,"width"))))
    for fp in _items(board.root,"footprint"):
        ref=_reference(fp)
        if not ref.startswith("R") or "dnp" in map(str,_get(fp,"attr")):
            continue
        value=next(str(v[2]) for v in _items(fp,"property") if v[1]=="Value")
        pins={int(p[1]):board.net(p) for p in _items(fp,"pad")}
        if not any(signal(n) for n in pins.values()):
            continue
        if value not in ("R_4x100R_0402_array","R_100R_0402","R_0R_0402"):
            raise ValueError(value)
        for i in range(1,len(pins)//2+1):
            j=len(pins)+1-i
            if not signal(pins[i]):
                i,j=j,i
            key=signal(pins[i])
            if not key or (pins[j]!="GND" and signal(pins[j])!=key):
                raise ValueError((ref,i,j,pins))
            a,b=f"{ref}.{i}",f"{ref}.{j}"
            if value=="R_0R_0402":
                join(a,b)
            else:
                parts[key].append((a,None if pins[j]=="GND" else b,100.))
    for key in sorted(ports):
        names=sorted(ports[key],key=lambda n:(not n.startswith("U1"),n))
        edges=[(root(a),root(b),d,l,w) for a,b,d,l,w in traces[key] if root(a)!=root(b)]
        if geometry is not None:
            geometry[key]=[span for span,(a,b,*_) in zip(spans[key],traces[key]) if root(a)!=root(b)]
        loads=[(root(a),root(b),r) for a,b,r in parts[key]]
        yield key,names,[root(n) for n in names],edges,loads,vias[key]

def section(board,f,layer,width):
    i=board.layers.index(layer)
    refs=[board.layers[1]] if i==0 else [board.layers[i-1]]
    if 0<i<len(board.layers)-1:
        refs.append(board.layers[i+1])
    plies=[_dielectric(board,layer,r,{})[0] for r in refs]
    spec=dict(width_mm=width,gap_mm=.2,pair_gap_mm=.2,length_mm=1,
              height_mm=plies[0]["thickness_mm"],thickness_mm=board.thickness[layer],
              er=plies[0]["er"],tan_delta=plies[0]["tan_delta"],frequency_hz=f.tolist())
    if len(plies)==2:
        spec.update(kind="stripline",top_height_mm=plies[1]["thickness_mm"])
    return spec


def propagation(board,f,layer,width):
    """Extract isolated-line propagation from a short uniform section."""
    r=bundle.solve(section(board,f,layer,width),groups=[["trace"]])
    s=np.array(r["s_real"])+1j*np.array(r["s_imag"])
    return line_parameters(s)


def line_parameters(s):
    a,t=s[:,0,0],s[:,1,0]
    z=50*np.sqrt(((1+a)**2-t*t)/((1-a)**2-t*t))
    gamma=np.arccosh((1-a*a+t*t)/(2*t))
    return z,gamma


def solve_network(ports,edges,loads,lines):
    """Stamp line admittances and resistors. Excite all matched ports together."""
    nodes=set(ports)
    for a,b,*_ in edges+loads:
        nodes.update((a,b))
    nodes.discard(None)
    seen={ports[0]}
    for _ in range(len(nodes)):
        before=len(seen)
        for a,b,*_ in edges+loads:
            if b is not None and (a in seen or b in seen):
                seen.update((a,b))
        if before==len(seen):
            break
    if seen!=nodes or len(set(ports))!=len(ports):
        raise ValueError("Disconnected route or coincident ports")
    index={node:i for i,node in enumerate(ports+sorted(nodes-set(ports),key=str))}
    n=len(ports)
    y=np.zeros((len(next(iter(lines.values()))[0]),len(nodes),len(nodes)),complex)
    def stamp(a,b,diagonal,transfer):
        i=index[a]
        y[:,i,i]+=diagonal
        if b is not None:
            j=index[b]
            y[:,j,j]+=diagonal
            y[:,i,j]+=transfer
            y[:,j,i]+=transfer
    for a,b,d,layer,width in edges:
        z,gamma=lines[layer,width]
        stamp(a,b,1/(z*np.tanh(gamma*d)),-1/(z*np.sinh(gamma*d)))
    for a,b,r in loads:
        stamp(a,b,1/r,-1/r)
    y[:,:n,:n]+=np.eye(n)/50
    rhs=np.broadcast_to(np.eye(len(nodes),n)/25,(len(y),len(nodes),n))
    s=np.linalg.solve(y,rhs)[:,:n]-np.eye(n)
    if not np.isfinite(s).all() or np.max(abs(s-s.transpose(0,2,1)))>1e-6 or np.linalg.norm(s,2,axis=(1,2)).max()>1.000001:
        raise ValueError("Network failed numerical checks")
    return s


def roundtrip(path,f,matrix,names):
    import skrf as rf
    network=rf.Network(str(path))
    if (network.port_names!=names or network.s.shape!=matrix.shape or
            not np.array_equal(network.f,f) or not np.all(network.z0==50)):
        raise ValueError("Touchstone grid, reference or port map changed on export")
    delta=float(np.max(abs(network.s-matrix)))
    if not np.isfinite(delta) or delta>1e-9:
        raise ValueError("Touchstone matrix changed on export")
    return dict(max_error=delta,entries=matrix.size,reader="scikit-rf "+rf.__version__,
                sha256=hashlib.sha256(path.read_bytes()).hexdigest())


def run(board,out):
    from emlab import bankio
    groups=list(graph(board))
    expected={c+"."+k for c in "AB" for k in
              [*(f"DQ{i}" for i in range(16)),*(f"CA{i}" for i in range(7)),
               "CS0","CS1","DMI0","DMI1",*(s+"_"+v for s in ("CK","RDQS0","RDQS1","WCK0","WCK1") for v in "PN")]}
    if {g[0] for g in groups}!=expected|{"RESET"}:
        raise ValueError("Unexpected LPDDR5 signal inventory")
    count=sum(len(g[1]) for g in groups)
    if count!=186:
        raise ValueError("Unexpected physical port count")
    f=np.linspace(2e8,8e9,40)
    lines={}
    names=[]
    rows=[]
    charts=[]
    matrix=np.zeros((len(f),count,count),complex)
    for key,pins,ports,edges,loads,vias in groups:
        for _,_,_,layer,width in edges:
            if (layer,width) not in lines:
                lines[layer,width]=propagation(board,f,layer,width)
        s=solve_network(ports,edges,loads,lines)
        i=len(names)
        names.extend(key+"_"+pin for pin in pins)
        matrix[:,i:i+len(pins),i:i+len(pins)]=s
        for j,pin in enumerate(pins):
            rows.append((i+j+1,key,pin,board.pad_net(pin),sum(e[2] for e in edges),vias,len(loads)))
        if key in ("A.DQ0","B.RDQS0_P","B.CK_P","A.CA0","RESET"):
            charts.append(dict(name=key+" from "+pins[0],x=f/1e9,xunit="GHz",yunit="dB",
                               lines={pin:20*np.log10(np.maximum(abs(s[:,j,0]),1e-15)) for j,pin in enumerate(pins)}))
    out.mkdir(exist_ok=True,parents=True)
    with (out/"ports.csv").open("w",newline="") as fh:
        w=csv.writer(fh)
        w.writerow(["port","signal","pin","net","total_branch_trace_mm","vias","resistors_100ohm"])
        w.writerows(rows)
    bankio.write(out/"screen.s186p",f,matrix,50,names=names)
    result=dict(roundtrip=roundtrip(out/"screen.s186p",f,matrix,names),signals=len(groups),ports=count,frequencies=len(f),cross_sections=len(lines),
                signal_vias=sum(g[-1] for g in groups),sha256=board.digest,
                warnings=["Independent transmission-line networks. Off-block zeros represent omitted coupling.",
                          "Ideal via and pad nodes. No launches, package, mask, roughness or return discontinuities.",
                          "Uniform adjacent planes assumed. Nominal resistors from layout values, DNP omitted.",
                          "Arc length retained. Bend discontinuities and meander self-coupling omitted."])
    (out/"summary.json").write_text(json.dumps(result,indent=2))
    report.render(out/"report.html","LPDDR5 topology screening · isolated signals",result,charts)
    return result


if __name__=="__main__":
    from benchmarks.lpddr5_window import load_board
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("board",type=Path)
    parser.add_argument("--out",type=Path,default=Path("runs/lp5bus"))
    args=parser.parse_args()
    print(run(load_board(args.board),args.out))
