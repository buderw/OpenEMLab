"""Joint multiconductor extraction on the pinned LPDDR5 board."""
import argparse
from collections import defaultdict
import csv
import json
from pathlib import Path

import numpy as np

from benchmarks import lpddr5_bus as bus
from benchmarks.lpddr5_coupled import solve
from emlab import bankio,bundle


def sections(groups,geometry,max_gap=.35,min_length=.10):
    """Sweep parallel traces in axial order. Merge unchanged adjacent sets."""
    buckets=defaultdict(list)
    singles=[]
    spans=[]
    for key,_,_,edges,_,_ in groups:
        for idx,((a,b,d,layer,w),span) in enumerate(zip(edges,geometry[key],strict=True)):
            if span is None:
                singles.append((a,b,d,layer,w))
                continue
            p,q=np.asarray(span,float)
            u=(q-p)/d
            if u[0]<0 or (u[0]==0 and u[1]<0):
                p,q,a,b,u=q,p,b,a,-u
            lo,hi=round(float(p@u),10),round(float(q@u),10)
            buckets[layer,tuple(u.round(8))].append((float(p@[-u[1],u[0]]),lo,hi,key,idx,a,b,w))
    for (layer,_),traces in buckets.items():
        traces.sort()
        events=defaultdict(list)
        for i,(_,lo,hi,*_) in enumerate(traces):
            events[lo].append(i)
            events[hi].append(i)
        active=set()
        previous={}
        runs=[]
        for x in sorted(events):
            active.symmetric_difference_update(events[x])
            clusters=[]
            for i in sorted(active):
                if clusters:
                    j=clusters[-1][-1]
                    gap=traces[i][0]-traces[j][0]-(traces[i][-1]+traces[j][-1])/2
                    if 1e-5<gap<=max_gap+1e-9:
                        clusters[-1].append(i)
                        continue
                clusters.append([i])
            current={tuple(c) for c in clusters if len(c)>1}
            for c in sorted(previous.keys()-current):
                start=previous.pop(c)
                if x-start>=min_length:
                    runs.append((start,x,c))
            for c in current:
                previous.setdefault(c,x)
        def node(i,x):
            _,lo,hi,k,idx,a,b,w=traces[i]
            return a if x==lo else b if x==hi else ("cut",k,idx,x)
        cursor={i:t[1] for i,t in enumerate(traces)}
        def independent(i,end):
            if end>cursor[i]:
                singles.append((node(i,cursor[i]),node(i,end),end-cursor[i],layer,traces[i][-1]))
        for start,end,c in sorted(runs):
            if any(0<start-cursor[i]<.001 for i in c):
                start+=.001
            if any(0<traces[i][2]-end<.001 for i in c):
                end-=.001
            if end-start<min_length:
                continue
            for i in c:
                independent(i,start)
                cursor[i]=end
            widths=tuple(traces[i][-1] for i in c)
            gaps=tuple(round(traces[j][0]-traces[i][0]-(traces[j][-1]+traces[i][-1])/2,5)
                       for i,j in zip(c,c[1:]))
            terminals=[node(i,x) for x in (start,end) for i in c]
            spans.append((terminals,end-start,(layer,widths,gaps),[traces[i][3] for i in c]))
        for i,t in enumerate(traces):
            independent(i,t[2])
    return singles,spans


def admittance(s):
    eye=np.eye(s.shape[-1])
    return np.linalg.solve(eye+s,eye-s)/50


def blocks(board,f,spans,cache):
    for nodes,length,key,names in spans:
        if key not in cache:
            layer,widths,gaps=key
            spec=bus.section(board,f,layer,widths[0])
            cache[key]=bundle.solve(spec,groups=[[str(i)] for i in range(len(names))],
                                    widths_mm=widths,gaps_mm=gaps,per_length=True)
        z,y=cache[key]
        s=np.array([bundle._wave(a,b,length*.001,50) for a,b in zip(z,y)])
        yield nodes,admittance(s)


def insert_transition(groups,geometry,folder):
    """Remove the pinned breakout between the exact two 3D port planes."""
    import skrf as rf
    meta=json.loads((folder/"summary.json").read_text())
    n=rf.Network(str(folder/"channel.s4p"))
    with (folder/"matrices.csv").open() as stream:
        reference=np.array([complex(float(r["S_real"]),float(r["S_imag"]))
                            for r in csv.DictReader(stream)]).reshape(-1,4,4)
    if (n.port_names!=["near+","near-","far+","far-"] or not np.all(n.z0==50)
            or meta["window_mm"]!=[0,0,1.56,2.09] or not np.array_equal(n.f,np.arange(6,17)*5e8)
            or not np.allclose(n.s,reference,atol=1e-10,rtol=0)):
        raise ValueError("Expected RDQS0 single-ended transition and matching summary")
    expected=[(key,l) for l in ("B.Cu","F.Cu") for key in ("B.RDQS0_P","B.RDQS0_N")]
    if [(bus.signal(p["net"]),p["signal"]) for p in meta["ports"]]!=expected:
        raise ValueError("Unexpected RDQS0 port order")
    cuts={}
    for p in meta["ports"]:
        key=bus.signal(p["net"])
        x,y,_=p["position_mm"]
        cuts[key,p["signal"]]=np.array([159.68-y,86.22+x])
    terminals=[]
    for layer in ("B.Cu","F.Cu"):
        for key in ("B.RDQS0_P","B.RDQS0_N"):
            if (key,layer) not in cuts:
                raise ValueError("Unexpected RDQS0 port assignment")
            terminals.append(("3D",key,layer))
    updated=[]
    for key,pins,nodes,edges,loads,vias in groups:
        if (key,"B.Cu") not in cuts:
            updated.append((key,pins,nodes,edges,loads,vias))
            continue
        kept=[]
        coords=[]
        trimmed=set()
        removed=0
        for edge,span in zip(edges,geometry[key],strict=True):
            a,b,d,l,w=edge
            if span is not None and (key,l) in cuts:
                p,q=np.array(span,dtype=float)
                if p[1]>q[1]:
                    a,b,p,q=b,a,q,p
                if 86.22<=p[1] and q[1]<=87.78:
                    removed+=1
                    continue
                cut=cuts[key,l]
                if p[1]<cut[1]<q[1]:
                    if l in trimmed or not np.allclose([p[0],q[0]],cut[0],atol=1e-6,rtol=0):
                        raise ValueError("Ambiguous cut plane")
                    trimmed.add(l)
                    if l=="B.Cu":
                        b,q=("3D",key,l),cut
                    else:
                        a,p=("3D",key,l),cut
                    edge=(a,b,float(q[1]-p[1]),l,w)
                    span=(p,q)
            kept.append(edge)
            coords.append(span)
        if removed!=2 or trimmed!={"B.Cu","F.Cu"}:
            raise ValueError("Unexpected breakout topology")
        geometry[key]=coords
        updated.append((key,pins,nodes,kept,loads,vias))
    return updated,n.f,(terminals,admittance(n.s))


def run(board,out,transition=None,*,clusters=None,strobes=None):
    geometry={}
    groups=list(bus.graph(board,geometry))
    names=[key+"_"+pin for key,pins,*_ in groups for pin in pins]
    ports=[p for _,_,nodes,*_ in groups for p in nodes]
    if len(groups)!=75 or len(names)!=186:
        raise ValueError("Unexpected board inventory")
    f=np.linspace(2e8,8e9,40)
    extra=[]
    proofs={}
    if clusters:
        from benchmarks.lpddr5_clusters import embed
        groups,f,extra,proofs=embed(board.digest,groups,geometry,clusters)
    if transition:
        groups,f,block=insert_transition(groups,geometry,transition)
        extra.append(block)
    strobe_proofs={}
    if strobes:
        from hashlib import sha256
        from benchmarks.lpddr5_strobes import embed as embed_strobes
        for path in ("A.RDQS1/mesh10.json","B.RDQS0/solution.json"):
            strobe_proofs[path]=sha256((strobes/path).read_bytes()).hexdigest()
        if not transition:
            raise ValueError("Supplemental strobes require the first transition")
        groups,added=embed_strobes(board,groups,geometry,strobes,f)
        extra.extend(added)
    singles,spans=sections(groups,geometry)
    original=defaultdict(float)
    split=defaultdict(float)
    for key,_,_,edges,_,_ in groups:
        for _,_,d,l,w in edges:
            original[l,w]+=d
    for _,_,d,l,w in singles:
        split[l,w]+=d
    for _,d,(l,widths,_),_ in spans:
        for w in widths:
            split[l,w]+=d
    if original.keys()!=split.keys() or any(abs(original[k]-split[k])>1e-6 for k in original):
        raise ValueError("Section lengths changed")
    isolated={k:bus.propagation(board,f,*k) for k in original}
    loads=[load for group in groups for load in group[4]]
    cache={}
    from itertools import chain
    elements=chain(blocks(board,f,spans,cache),extra)
    s,residual=solve(f,ports,singles,[],loads,isolated,{},elements)
    out.mkdir(exist_ok=True,parents=True)
    path=out/"multi.s186p"
    bankio.write(path,f,s,50,names=names)
    distribution=defaultdict(float)
    with (out/"overlaps.csv").open("w",newline="") as stream:
        writer=csv.writer(stream)
        writer.writerow(["length_mm","layer","widths_mm","gaps_mm","signals"])
        for _,d,(layer,widths,gaps),keys in spans:
            distribution[len(keys)]+=d*len(keys)
            writer.writerow([d,layer,*[" ".join(map(str,a)) for a in (widths,gaps,keys)]])
    result=dict(strobe_proofs=strobe_proofs,cluster_proofs=proofs,cluster_count=len(proofs),field_blocks=len(extra),transition=str(transition) if transition else None,signals=len(groups),ports=len(ports),sha256=board.digest,
                paired_signals=len({k for e in spans for k in e[-1]}),
                spans=len(spans),cross_sections=len(cache),total_mm=sum(original.values()),
                paired_mm=sum(distribution.values()),conductor_mm_by_group_size=dict(distribution),
                max_relative_residual=residual,roundtrip=bus.roundtrip(path,f,s,names),
                warnings=["Selected straight parallel same-layer neighbors only.",
                          "Outside any supplied 3D block, ideal vias, uniform planes and no launch or bend fields."])
    (out/"summary.json").write_text(json.dumps(result,indent=2))
    return result


if __name__=="__main__":
    from benchmarks.lpddr5_window import load_board
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("board",type=Path)
    parser.add_argument("--out",type=Path,default=Path("runs/lp5multi"))
    parser.add_argument("--transition",type=Path,help="RDQS0 3D result directory")
    parser.add_argument("--clusters",type=Path,help="Validated multi-branch via results")
    parser.add_argument("--strobes",type=Path,help="Additional field-solved strobe paths")
    args=parser.parse_args()
    target=args.out/args.transition.name if args.transition else args.out
    if args.clusters:
        target=target/"clusters"
    if args.strobes:
        target=target/"strobes"
    print(run(load_board(args.board),target,args.transition,clusters=args.clusters,strobes=args.strobes))
