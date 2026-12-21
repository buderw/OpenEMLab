"""Parallel-run coupling screen for the pinned LPDDR5 layout."""
import argparse
from collections import defaultdict
import csv
import json
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu

from benchmarks import lpddr5_bus as bus
from emlab import bankio, bundle


def partition(groups,geometry,max_gap=.35,min_length=.25):
    """Pair adjacent equal-width parallel segments once per interval."""
    buckets=defaultdict(list)
    singles=[]
    paired=[]
    for key,_,_,edges,_,_ in groups:
        for idx,((a,b,d,layer,w),span) in enumerate(zip(edges,geometry[key],strict=True)):
            if span is None:
                singles.append((a,b,d,layer,w))
                continue
            p,q=np.array(span,float)
            u=(q-p)/d
            if u[0]<0 or (u[0]==0 and u[1]<0):
                p,q,a,b,u=q,p,b,a,-u
            lo,hi=round(float(p@u),10),round(float(q@u),10)
            offset=float(p@[-u[1],u[0]])
            buckets[layer,tuple(u.round(8))].append((offset,key,idx,lo,hi,a,b,w))
    for (layer,_),traces in buckets.items():
        traces.sort()
        intervals=defaultdict(list)
        for i,(offset,key,idx,lo,hi,a,b,w) in enumerate(traces):
            if hi-lo<min_length:
                continue
            for j in range(i+1,len(traces)):
                y,k,_,l,h,_,_,width=traces[j]
                if y-offset>max_gap+(w+width)/2 and width==w:
                    break
                gap=round(y-offset-w,5)
                start,end=max(lo,l),min(hi,h)
                if k==key or width!=w or not 0<gap<=max_gap or end-start<min_length:
                    continue
                # Keep only overlaps with no intervening parallel trace.
                if any(min(end,t[4])>max(start,t[3]) for t in traces[i+1:j]):
                    continue
                intervals[gap].append((start,end,i,j))
        used=defaultdict(list)
        def node(i,x):
            _,k,idx,lo,hi,a,b,_=traces[i]
            return a if x==lo else b if x==hi else ("cut",k,idx,x)
        for gap in sorted(intervals):
            for start,end,i,j in intervals[gap]:
                # Closer neighbors have priority. Never double stamp a span.
                if any(min(end,h)>max(start,l) for k in (i,j) for l,h in used[k]):
                    continue
                # A nanometre remnant behaves like a near-short in the Y matrix.
                # Move the shared cut inward and retain that length as single line.
                ends=[v for k in (i,j) for v in traces[k][3:5]]
                ends.extend(v for k in (i,j) for interval in used[k] for v in interval)
                if any(0<start-x<.001 for x in ends):
                    start+=.001
                if any(0<x-end<.001 for x in ends):
                    end-=.001
                if end-start<min_length:
                    continue
                terminals=[node(k,x) for x in (start,end) for k in (i,j)]
                paired.append((terminals,end-start,layer,traces[i][7],gap,traces[i][1],traces[j][1]))
                for k in (i,j):
                    used[k].append((start,end))
        for i,(_,key,idx,lo,hi,a,b,w) in enumerate(traces):
            for start,end in sorted(used[i])+[(hi,hi)]:
                if start>lo:
                    singles.append((node(i,lo),node(i,start),start-lo,layer,w))
                lo=end
    return singles,paired


def modes(spec,gap):
    """Even and odd propagation per millimetre from the same symmetric section."""
    r=bundle.solve(dict(spec,gap_mm=gap,lanes=1))
    s=np.array(r["s_real"])+1j*np.array(r["s_imag"])
    for sign in (1,-1):
        t=np.array([[1,sign,0,0],[0,0,1,sign]])/np.sqrt(2)
        yield bus.line_parameters(t@s@t.T)


def solve(f,ports,singles,pairs,loads,isolated,coupled,blocks=()):
    index={p:i for i,p in enumerate(ports)}
    if len(index)!=len(ports):
        raise ValueError("Duplicate port node")
    rows=[]
    cols=[]
    values=[]
    def add(a,b,v):
        rows.append(index.setdefault(a,len(index)))
        cols.append(index.setdefault(b,len(index)))
        values.append(np.broadcast_to(v,f.shape))

    def line(z,g,d):
        return 1/(z*np.tanh(g*d)),-1/(z*np.sinh(g*d))

    for a,b,d,layer,w in singles:
        diag,transfer=line(*isolated[layer,w],d)
        for p,q in ((a,b),(b,a)):
            add(p,p,diag)
            add(p,q,transfer)
    for nodes,d,layer,w,gap,*_ in pairs:
        even,odd=[line(z,g,d) for z,g in coupled[layer,w,gap]]
        for i,p in enumerate(nodes):
            for j,q in enumerate(nodes):
                k=int(i//2!=j//2)
                add(p,q,(even[k]+(-1)**(i+j)*odd[k])/2)
    for terminals,admittance in blocks:
        if admittance.shape!=(len(f),len(terminals),len(terminals)):
            raise ValueError("Inconsistent block terminals or frequency count")
        for i,a in enumerate(terminals):
            for j,b in enumerate(terminals):
                add(a,b,admittance[:,i,j])
    for a,b,r in loads:
        add(a,a,1/r)
        if b is not None:
            add(b,b,1/r)
            add(a,b,-1/r)
            add(b,a,-1/r)
    for p in ports:
        add(p,p,1/50)
    size=len(index)
    n=len(ports)
    rhs=np.eye(size,n,dtype=complex)/25
    s=np.empty((len(f),n,n),complex)
    worst=0.
    for i,data in enumerate(np.asarray(values).T):
        y=coo_matrix((data,(rows,cols)),shape=(size,size)).tocsc()
        factor=splu(y)
        for start in range(0,n,16):
            sl=slice(start,start+16)
            x=factor.solve(rhs[:,sl])
            worst=max(worst,float(np.linalg.norm(y@x-rhs[:,sl],axis=0).max()*25))
            s[i,:,sl]=x[:n]
        s[i]-=np.eye(n)
    if worst>1e-8 or not np.isfinite(s).all() or np.max(abs(s-s.transpose(0,2,1)))>1e-6 or np.linalg.norm(s,2,axis=(1,2)).max()>1.000001:
        raise ValueError(f"Coupled network failed numerical checks, residual {worst:g}")
    return s,worst


def run(board,out):
    geometry={}
    groups=list(bus.graph(board,geometry))
    names=[key+"_"+pin for key,pins,*_ in groups for pin in pins]
    ports=[p for _,_,nodes,*_ in groups for p in nodes]
    if len(groups)!=75 or len(names)!=186:
        raise ValueError("Unexpected board inventory")
    singles,pairs=partition(groups,geometry)
    original=defaultdict(float)
    split=defaultdict(float)
    for key,_,_,edges,_,_ in groups:
        for _,_,d,l,w in edges:
            original[l,w]+=d
    for _,_,d,l,w in singles:
        split[l,w]+=d
    for _,d,l,w,*_ in pairs:
        split[l,w]+=2*d
    if original.keys()!=split.keys() or any(abs(original[k]-split[k])>.001 for k in original):
        raise ValueError("Section length changed during partitioning")
    f=np.linspace(2e8,8e9,40)
    isolated={(l,w):bus.propagation(board,f,l,w) for l,w in sorted({e[3:] for e in singles})}
    coupled={(l,w,g):list(modes(bus.section(board,f,l,w),g))
             for l,w,g in sorted({e[2:5] for e in pairs})}
    loads=[load for group in groups for load in group[4]]
    s,residual=solve(f,ports,singles,pairs,loads,isolated,coupled)
    out.mkdir(exist_ok=True,parents=True)
    path=out/"parallel.s186p"
    bankio.write(path,f,s,50,names=names)
    with (out/"overlaps.csv").open("w",newline="") as stream:
        writer=csv.writer(stream)
        writer.writerow(["length_mm","layer","width_mm","gap_mm","signal_a","signal_b"])
        writer.writerows(e[1:] for e in pairs)
    signal_names=[key for key,pins,*_ in groups for _ in pins]
    peak=np.max(abs(s),axis=0)
    strongest=[]
    for i,key in enumerate(signal_names):
        candidates=[j for j,k in enumerate(signal_names) if k!=key]
        j=max(candidates,key=lambda j:peak[j,i])
        sample=int(np.argmax(abs(s[:,j,i])))
        strongest.append((names[i],names[j],f[sample],20*np.log10(max(peak[j,i],1e-15))))
    with (out/"strongest.csv").open("w",newline="") as stream:
        writer=csv.writer(stream)
        writer.writerow(["driven_pin","other_signal_pin","frequency_Hz","peak_single_ended_dB"])
        writer.writerows(strongest)
    total=sum(e[2] for group in groups for e in group[3])
    covered=2*sum(e[1] for e in pairs)
    result=dict(signals=len(groups),ports=len(ports),sha256=board.digest,
                paired_signals=len({k for e in pairs for k in e[-2:]}),
                spans=len(pairs),cross_sections=len(coupled),total_mm=total,paired_mm=covered,
                max_relative_residual=residual,roundtrip=bus.roundtrip(path,f,s,names),
                warnings=["Only selected parallel same-layer equal-width runs are coupled.",
                          "No simultaneous third neighbor, bend, via, pad or return discontinuity coupling.",
                          "Ideal vias, nominal loads, smooth copper and uniform planes. Screening only."])
    (out/"summary.json").write_text(json.dumps(result,indent=2))
    return result


if __name__=="__main__":
    from benchmarks.lpddr5_window import load_board
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("board",type=Path)
    parser.add_argument("--out",type=Path,default=Path("runs/lp5coupled"))
    args=parser.parse_args()
    print(run(load_board(args.board),args.out))
