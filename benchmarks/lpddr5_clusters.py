"""Find and solve adjacent LPDDR5 data-via fanouts with all four branches."""
import argparse
import hashlib
from collections import defaultdict
import json
from pathlib import Path

import numpy as np

from benchmarks import lpddr5_bus as bus
from benchmarks.lpddr5_window import export_window,load_board
from emlab import cutout

LAYERS=[("near","F.Cu"),("far","F.Cu"),("far","B.Cu"),("far","In3.Cu")]


def star(key,via,edges,spans,top,bottom):
    """All incident edges must exit perpendicular to an axial window face."""
    cuts={}
    for index,((a,b,d,layer,width),span) in enumerate(zip(edges,spans,strict=True)):
        if via not in (a,b):
            continue
        if span is None:
            raise ValueError("arc at via")
        p,q=np.array(span if a==via else span[::-1],float)
        end="near" if q[1]<top else "far"
        y=top if end=="near" else bottom
        if (abs(p[0]-q[0])>1e-7 or not min(p[1],q[1])<y<max(p[1],q[1])
                or abs(y-q[1])<.001 or (end,layer) in cuts):
            raise ValueError("branch lacks straight port clearance")
        cuts[end,layer]=dict(index=index,x=float(p[0]),y=y,width=width)
    if set(cuts)!=set(LAYERS):
        raise ValueError("different via topology")
    return [dict(key=key,layer=l,end=e,**cuts[e,l]) for e,l in LAYERS]


def discover(board,groups,geometry):
    routes={k:edges for k,_,_,edges,*_ in groups}
    rows=defaultdict(list)
    skipped={}
    for v in board.barrels:
        key=bus.signal(v.net)
        if not key:
            continue
        x,y=v.center
        top,bottom=round(y-1.10,6),round(y+.36,6)
        try:
            cuts=star(key,v.name,routes[key],geometry[key],top,bottom)
        except ValueError as exc:
            skipped[v.name]=str(exc)
            continue
        rows[top,bottom].append((x,key,v,cuts))
    for (top,bottom),row in rows.items():
        clusters=[]
        for item in sorted(row,key=lambda t:t[0]):
            if not clusters or item[0]-clusters[-1][-1][0]>.8:
                clusters.append([])
            clusters[-1].append(item)
        for cluster in clusters:
            if len(cluster)<2:
                skipped[cluster[0][2].name]="no adjacent compatible via"
                continue
            xmin,xmax=cluster[0][0],cluster[-1][0]
            grounds=[v for v in board.barrels if v.net=="GND" and top+.21<v.center[1]<bottom-.21
                     and xmin-1.3<v.center[0]<xmax+1.3]
            if not grounds:
                skipped.update({t[2].name:"no local ground via" for t in cluster})
                continue
            if len(cluster)>3:
                center=min(grounds,key=lambda g:min(abs(g.center[0]-x) for x in (xmin,xmax))).center[0]
                keep=sorted(cluster,key=lambda t:abs(t[0]-center))[:3]
                skipped.update({t[2].name:"outside three-via window" for t in cluster if t not in keep})
                cluster=sorted(keep,key=lambda t:t[0])
                xmin,xmax=cluster[0][0],cluster[-1][0]
                grounds=[v for v in grounds if xmin-1.3<v.center[0]<xmax+1.3]
            left=min(xmin-.32,min(v.center[0] for v in grounds)-.26)
            right=max(xmax+.32,max(v.center[0] for v in grounds)+.26)
            for v in board.barrels:
                x,y=v.center
                if top-.2<y<bottom+.2:
                    if x<xmin and v.net!="GND":
                        left=max(left,x+.21)
                    if x>xmax and v.net!="GND":
                        right=min(right,x-.21)
            bounds=[round(left,6),top,round(right,6),bottom]
            selected=[t[2].name for t in cluster]
            inside=[v for v in board.barrels if left<v.center[0]<right and top<v.center[1]<bottom]
            if (xmin-left<.205 or right-xmax<.205 or not any(v.net=="GND" for v in inside)
                    or any(v.name not in selected and v.net!="GND" for v in inside)):
                skipped.update({k:"overlapping via or insufficient side clearance" for k in selected})
                continue
            yield dict(bounds=bounds,nets=[t[2].net for t in cluster],vias=selected,
                       barrels=len(inside),cuts=[t[3][i] for i in range(4) for t in cluster])
    yield skipped


def condition(plan):
    # Intersections of independently simplified rings can form tiny slivers.
    # Only tighten the outline tolerance, never merge or delete copper features.
    for tol in (.012,.008,.006,.004):
        spec=plan["spec"]
        spec["curve_tolerance_mm"]=tol
        *_,xy,tri=cutout._geometry(spec)
        minimum=float(np.linalg.norm(xy[tri]-xy[np.roll(tri,1,axis=1)],axis=2).min())
        if minimum>=.00005:
            return
    raise ValueError("Planar mesh contains sub-50 nm edges after contour refinement")


def prepare(board,out):
    geometry={}
    groups=list(bus.graph(board,geometry))
    *plans,skipped=discover(board,groups,geometry)
    out.mkdir(parents=True,exist_ok=True)
    prepared=[]
    for plan in plans:
        name=plan["vias"][0]
        try:
            import shapely as sh
            rect=sh.box(*plan["bounds"])
            pads=[pin for pin,((net,_),shape) in board.contacts.items()
                  if net not in plan["nets"] and rect.contains(shape)]
            plan["unloaded_pads"]=pads
            boardfile=export_window(board,out/name,plan["bounds"],plan["barrels"],allow_pad_copper=pads)
        except ValueError as exc:
            skipped.update({v:str(exc) for v in plan["vias"]})
            continue
        a,b,c,d=plan["bounds"]
        plan["spec"]=dict(board=boardfile.as_posix(),nets=plan["nets"],reference_net="GND",
            bounds_mm=[0,0,round(d-b,6),round(c-a,6)],near_layers=["F.Cu","In1.Cu"],
            far_layers=["F.Cu","In1.Cu"],far_branch_layers=[["B.Cu","In4.Cu"],["In3.Cu","In2.Cu","In4.Cu"]],
            large_mesh=True,max_tetrahedra=300000,max_free_edges=340000,mesh_mm=.35,bisect_mesh=True,
            air_cells=4,air_mm=.35,max_dielectric_step_mm=.08,curve_tolerance_mm=.012,
            frequency_hz=(np.arange(6,17)*5e8).tolist(),factorization="recycled",backend="auto")
        condition(plan)
        prepared.append(plan)
    result=dict(board=board.digest,plans=prepared,skipped=skipped)
    (out/"plans.json").write_text(json.dumps(result,indent=2))
    return result


def evidence(plan,folder):
    """Bind the field solution to its board fragment, terminals and settings."""
    case=folder/plan["vias"][0]
    digest=hashlib.sha256(json.dumps(plan,sort_keys=True).encode())
    for filename in ("window.kicad_pcb","field.json"):
        digest.update((case/filename).read_bytes())
    return digest.hexdigest()


def embed(digest,groups,geometry,folder):
    """Validate saved fields and replace each ideal via star exactly once."""
    from benchmarks.lpddr5_multi import admittance
    from emlab.acceptance import integrity
    data=json.loads((folder/"plans.json").read_text())
    if data["board"]!=digest:
        raise ValueError("Via fields do not match board revision")
    f=np.arange(6,17)*5e8
    routes={k:edges for k,_,_,edges,*_ in groups}
    blocks=[]
    proofs={}
    modified=set()
    for plan in data["plans"]:
        name=plan["vias"][0]
        case=folder/name
        proofs[name]=evidence(plan,folder)
        r=json.loads((case/"field.json").read_text())
        s=np.asarray(r["s_real"])+1j*np.asarray(r["s_imag"])
        if (not np.array_equal(f,r["frequency_hz"]) or r["z0_ohm"]!=50
                or s.shape!=(len(f),len(plan["cuts"]),len(plan["cuts"]))
                or any(check["status"]!="PASS" for check in integrity(f,s,r["max_relative_residual"]))):
            raise ValueError("Invalid local field solution")
        terminals=[]
        for p,c in zip(r["ports"],plan["cuts"],strict=True):
            key,i=c["key"],c["index"]
            if (p["end"]!=c["end"] or p["signal"]!=c["layer"] or bus.signal(p["net"])!=key
                    or abs(plan["bounds"][2]-p["position_mm"][1]-c["x"])>2e-6
                    or abs(plan["bounds"][1]+p["position_mm"][0]-c["y"])>2e-6
                    or abs(p["width_mm"]-c["width"])>2e-6):
                raise ValueError("Saved port no longer matches plan")
            if (key,i) in modified:
                raise ValueError("Overlapping field blocks")
            modified.add((key,i))
            a,b,d,l,w=routes[key][i]
            u,v=np.array(geometry[key][i],float)
            via=plan["vias"][plan["nets"].index(p["net"])]
            port=("field",name,key,c["end"],l)
            cut=np.array([c["x"],c["y"]])
            if (via not in (a,b) or l!=c["layer"] or abs(w-c["width"])>1e-8 or
                    abs(np.linalg.norm(u-cut)+np.linalg.norm(v-cut)-d)>1e-8):
                raise ValueError("Field cut missing from route")
            if via==a:
                u,a=cut,port
            else:
                v,b=cut,port
            routes[key][i]=(a,b,float(np.linalg.norm(u-v)),l,w)
            geometry[key][i]=(u,v)
            terminals.append(port)
        blocks.append((terminals,admittance(s)))
    if not blocks:
        raise ValueError("No solved via clusters")
    removed={v for plan in data["plans"] for v in plan["vias"]}
    if any(a in removed or b in removed for edges in routes.values() for a,b,*_ in edges):
        raise ValueError("Unreplaced ideal via branch")
    return groups,f,blocks,proofs


def extract(plan,out):
    case=out/plan["vias"][0]
    r=cutout.solve(plan["spec"],bus=True)
    for p,c in zip(r["ports"],plan["cuts"],strict=True):
        if (p["end"]!=c["end"] or p["signal"]!=c["layer"] or bus.signal(p["net"])!=c["key"]
                or abs(plan["bounds"][2]-p["position_mm"][1]-c["x"])>2e-6
                or abs(p["width_mm"]-c["width"])>2e-6):
            raise ValueError("Terminal does not match the routed trace")
    (case/"field.json").write_text(json.dumps(r,allow_nan=False))
    print(case,r["mesh"]["tetrahedra"],r["max_relative_residual"],flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--board",type=Path,default=Path("runs/lp5src/lpddr5-testbed.kicad_pcb"))
    parser.add_argument("--out",type=Path,default=Path("runs/lp5clusters"))
    parser.add_argument("--reuse-plans",action="store_true")
    args=parser.parse_args()
    data=(json.loads((args.out/"plans.json").read_text()) if args.reuse_plans else
          prepare(load_board(args.board),args.out))
    if not data["plans"]:
        raise SystemExit("No eligible via groups. Inspect plans.json")
    failed=[]
    for plan in data["plans"]:
        print(plan["vias"],plan["bounds"],flush=True)
        try:
            extract(plan,args.out)
        except ValueError as exc:
            failed.append(plan["vias"][0])
            print("Rejected",str(exc),flush=True)
    if failed:
        raise SystemExit("Incomplete via extraction for "+", ".join(failed))
