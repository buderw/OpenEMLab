"""Supplemental strobe transitions on the pinned LPDDR5 testbed."""
import json
from pathlib import Path

import numpy as np
from benchmarks import lpddr5_bus as bus
from benchmarks.lpddr5_window import load_board,export_window,WINDOWS
from emlab import acceptance,cutout

CASES={"A.RDQS1":((111.95,85.55,113.75,87.10),3,"B.Cu","F.Cu"),
       "B.RDQS0":(WINDOWS["second"],4,"F.Cu","B.Cu")}


def extract(board,root):
    for key,(bounds,count,near,far) in CASES.items():
        folder=root/key
        path=export_window(board,folder,bounds,count)
        a,b,c,d=bounds
        refs={"B.Cu":"In4.Cu","F.Cu":"In1.Cu"}
        spec=dict(board=path.as_posix(),nets=["/LPDDR5/LPDDR5_"+key+"_"+s for s in "PN"],
                  reference_net="GND",near_layers=[near,refs[near]],far_layers=[far,refs[far]],
                  bounds_mm=[0,0,round(d-b,6),round(c-a,6)],mesh_mm=.35,bisect_mesh=True,
                  air_mm=.35,air_cells=6,max_dielectric_step_mm=.06,curve_tolerance_mm=.012,
                  large_mesh=True,max_tetrahedra=300000,max_free_edges=340000,
                  frequency_hz=(np.arange(6,17)*5e8).tolist(),factorization="recycled",backend="auto")
        result=cutout.solve(spec)
        print(key,result["max_relative_residual"],result["mesh"]["tetrahedra"],flush=True)
        (folder/"solution.json").write_text(json.dumps(dict(board=board.digest,bounds=bounds,
                        spec=spec,result=result),allow_nan=False))


def trim(edges,spans,cuts,bounds,label):
    """Replace a continuous unbranched via path including any internal bends."""
    left,top,right,bottom=bounds
    trimmed=[]
    coords=[]
    internal=[]
    matched=[]
    for edge,span in zip(edges,spans,strict=True):
        a,b,d,l,w=edge
        if span is not None:
            p,q=np.asarray(span,float)
            if p[1]>q[1]:
                p,q,a,b=q,p,b,a
            if top<=p[1]<=q[1]<=bottom and left<=p[0]<=right and left<=q[0]<=right:
                internal.append((a,b))
                continue
            for terminal,x,y,width in cuts:
                if l!=terminal[-1] or not p[1]<y<q[1]:
                    continue
                if max(abs(p[0]-x),abs(q[0]-x),abs(width-w))>2e-6:
                    raise ValueError("Port is not on a perpendicular trace")
                if y==top:
                    matched.append((terminal,b))
                    b,q=terminal,np.array([x,y])
                elif y==bottom:
                    matched.append((terminal,a))
                    a,p=terminal,np.array([x,y])
                else:
                    raise ValueError("Unexpected port plane")
                edge=(a,b,float(np.linalg.norm(q-p)),l,w)
                span=(p,q)
        trimmed.append(edge)
        coords.append(span)
    if len(matched)!=2 or len({t for t,_ in matched})!=2:
        raise ValueError("Need two unique breakout terminals")
    node=matched[0][1]
    removed={node}
    while internal:
        adjacent=[pair for pair in internal if node in pair]
        if len(adjacent)!=1:
            raise ValueError("Branch or gap in replaced path")
        a,b=adjacent[0]
        internal.remove((a,b))
        node=b if node==a else a
        if node in removed:
            raise ValueError("Loop in replaced path")
        removed.add(node)
    if (node!=matched[1][1] or len([x for x in removed if str(x).startswith("via")])!=1
            or any(a in removed or b in removed for a,b,*_ in trimmed)):
        raise ValueError("Expected exactly one isolated signal via in "+label)
    return trimmed,coords


def embed(board,groups,geometry,folder,grid):
    from benchmarks.lpddr5_multi import admittance
    blocks=[]
    for key,(bounds,count,near,far) in CASES.items():
        saved=json.loads((folder/key/"solution.json").read_text())
        r=(json.loads((folder/key/"mesh10.json").read_text()) if key=="A.RDQS1"
           else saved["result"])
        s=np.asarray(r["s_real"])+1j*np.asarray(r["s_imag"])
        if (saved["board"]!=board.digest or tuple(saved["bounds"])!=bounds or
                not np.array_equal(grid,r["frequency_hz"]) or r["z0_ohm"]!=50 or
                s.shape!=(len(grid),4,4) or len(r["via_geometry"])!=count or
                any(c["status"]!="PASS" for c in acceptance.integrity(grid,s,r["max_relative_residual"]))):
            raise ValueError("Invalid strobe field evidence")
        expected=[(key+"_"+p,l) for l in (near,far) for p in "PN"]
        if [(bus.signal(p["net"]),p["signal"]) for p in r["ports"]]!=expected:
            raise ValueError("Strobe port ordering changed")
        cuts={}
        terminals=[]
        for (net,l),port in zip(expected,r["ports"],strict=True):
            x,y,_=port["position_mm"]
            terminal=("strobe",net,l)
            terminals.append(terminal)
            cuts.setdefault(net,[]).append((terminal,bounds[2]-y,round(bounds[1]+x,6),port["width_mm"]))
        updated=[]
        for net,pins,nodes,edges,loads,vias in groups:
            if net in cuts:
                edges,geometry[net]=trim(edges,geometry[net],cuts.pop(net),bounds,net)
            updated.append((net,pins,nodes,edges,loads,vias))
        if cuts:
            raise ValueError("Missing strobe net")
        groups=updated
        blocks.append((terminals,admittance(s)))
    return groups,blocks


def refine(root):
    for key in CASES:
        folder=root/key
        d=json.loads((folder/"solution.json").read_text())
        for dz,air in [(.08,4),(.045,8)]:
            r=cutout.solve(dict(d["spec"],frequency_hz=[3e9,5.5e9,8e9],factorization="auto",
                                max_dielectric_step_mm=dz,air_cells=air))
            (folder/f"mesh{air}.json").write_text(json.dumps(r,allow_nan=False))
        if key=="A.RDQS1":
            for dz,air,stem in [(.045,8,"mesh8full"),(.04,9,"mesh9"),(.035,10,"mesh10")]:
                r=cutout.solve(dict(d["spec"],max_dielectric_step_mm=dz,air_cells=air))
                (folder/f"{stem}.json").write_text(json.dumps(r,allow_nan=False))


if __name__=="__main__":
    root=Path("runs/lp5strobes")
    extract(load_board(Path("runs/lp5src/lpddr5-testbed.kicad_pcb")),root)
    refine(root)
