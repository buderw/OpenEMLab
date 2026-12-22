"""Field-driven planar refinement for extruded first-order Maxwell elements."""
import numpy as np


def indicators(mesh,basis,free,fields,pec,tags,eps,k,ntri,slabs):
    """Score interior flux jumps. Ignore sheet currents, outer faces and PEC volumes."""
    a,b=mesh.f2t
    ids=np.flatnonzero((b>=0)&~pec&(tags[a]>=0)&(tags[b]>=0))
    a,b=a[ids],b[ids]
    face=mesh.p.T[mesh.facets[:,ids].T]
    u,v,w=face.transpose(1,0,2)
    cross=np.cross(v-u,w-u)
    twice_area=np.linalg.norm(cross,axis=1)
    normal=cross/twice_area[:,None]
    weight=twice_area**1.5
    centers=mesh.p.T[mesh.t.T].mean(axis=1)
    offset=face.mean(axis=1)
    er=eps[tags]
    scores=np.zeros(ntri)
    vector=np.zeros(basis.N,complex)
    for column in fields.T:
        vector[free]=column
        field=basis.interpolate(vector)
        curl=field.curl[:,:,0].T
        mean=field.mean(axis=-1).T

        def flux(cells):
            # Lowest-order Nedelec E(x) = E(c) + curl(E) cross (x-c)/2.
            value=mean[cells]+.5*np.cross(curl[cells],offset-centers[cells])
            return er[cells]*np.einsum("ij,ij->i",normal,value)

        h=np.cross(normal,curl[a]-curl[b])
        d=k*(flux(a)-flux(b))
        jump=weight*(np.sum(abs(h)**2,axis=1)+abs(d)**2)
        # Extrusion stores each block of tetrahedra in base triangle order.
        score=np.bincount(a%ntri,jump,minlength=ntri)+np.bincount(b%ntri,jump,minlength=ntri)
        if not np.isfinite(score).all():
            raise ValueError("Nonfinite field indicator")
        if score.sum()>0:
            scores+=score/score.sum()
            block=3*ntri
            slabs+=(np.bincount(a//block,jump,minlength=len(slabs))+
                    np.bincount(b//block,jump,minlength=len(slabs)))/score.sum()
    return scores


def mark(scores,fraction):
    order=np.argsort(-scores,kind="stable")
    total=np.cumsum(scores[order])
    if total[-1]<=0:
        raise ValueError("No interior field jumps to refine")
    return order[:np.searchsorted(total,total[-1]*fraction)+1]


def study(solve_once,bisect,spec,settings,**kwargs):
    if (not isinstance(settings,dict) or settings.keys()-{"passes","fraction","tolerance","vertical_check","vertical_passes"}
            or spec.get("volume_mesher","extruded")!="extruded" or spec.get("frequency_workers",1)!=1
            or "adaptive_sweep" in spec):
        raise ValueError("adaptive_mesh requires a serial extruded discrete sweep and passes, fraction, tolerance.")
    zpasses=settings.get("vertical_passes",0)
    if type(zpasses)!=int or not 0<=zpasses<=12:
        raise ValueError("Use 0..12 vertical_passes.")
    vertical=settings.get("vertical_check",False)
    if type(vertical)!=bool or vertical and (spec.get("air_cells",1)>8 or spec.get("cells_per_ply",1)>4):
        raise ValueError("vertical_check requires a boolean and room to double air and ply subdivisions.")
    passes=settings.get("passes",3)
    fraction=settings.get("fraction",.4)
    tolerance=settings.get("tolerance",.01)
    if (type(passes)!=int or not 1<=passes<=10 or
            any(type(x) not in (int,float) or not 0<x<=1 for x in (fraction,tolerance))):
        raise ValueError("Use 1..10 refinement passes and fraction and tolerance in (0,1].")
    state={}
    history=[]
    stable=0
    for i in range(passes+1):
        result=solve_once(spec,refinement=state,**kwargs)
        s=np.array(result["s_real"])+1j*np.array(result["s_imag"])
        row={key:result["mesh"][key] for key in ("tetrahedra","free_edges")}
        history.append(row)
        if i:
            delta=float(abs(s-previous).max())
            row["peak_complex_change"]=delta
            stable=stable+1 if delta<=tolerance else 0
        if stable>=2 or i==passes:
            break
        previous=s
        selected=mark(state["score"],fraction)
        row["marked_triangles"]=len(selected)
        state["base"]=bisect(*state["base"],0,1,selected=selected)
    vertical_history=[]
    zstable=0
    for _ in range(zpasses):
        planes=result["mesh"]["z_planes_mm"]
        index=int(mark(state["slabs"],.5)[0])
        mid=(planes[index]+planes[index+1])/2
        state.setdefault("extra_z",[]).append(mid)
        result=solve_once(spec,refinement=state,**kwargs)
        previous=s
        s=np.array(result["s_real"])+1j*np.array(result["s_imag"])
        delta=float(abs(s-previous).max())
        vertical_history.append(dict(inserted_mm=mid,peak_complex_change=delta,
                                     tetrahedra=result["mesh"]["tetrahedra"],free_edges=result["mesh"]["free_edges"]))
        zstable=zstable+1 if delta<=tolerance else 0
        if zstable>=2:
            break
    result["adaptive_mesh"]=dict(history=history,stable=stable>=2,tolerance=tolerance,fraction=fraction)
    if zpasses:
        result["adaptive_mesh"].update(vertical_history=vertical_history,vertical_stable=zstable>=2)
        if zstable<2:
            result["warnings"].append("Vertical passes did not meet tolerance twice in succession.")
    result["warnings"].append("The XY stability flag excludes vertical, port and window sensitivity.")
    if stable<2:
        result["warnings"].append("Mesh did not meet the S change tolerance on two successive passes.")
    if vertical:
        planes=result["mesh"]["z_planes_mm"]
        mids=[(a+b)/2 for a,b in zip(planes,planes[1:])]
        trial=dict(state,extra_z=state.get("extra_z",[])+mids)
        check=solve_once(spec,refinement=trial,**dict(kwargs,out=None))
        refined=np.array(check["s_real"])+1j*np.array(check["s_imag"])
        delta=float(abs(refined-s).max())
        result["adaptive_mesh"]["vertical_check"]=dict(
            peak_complex_change=delta,within_tolerance=delta<=tolerance,
            tetrahedra=check["mesh"]["tetrahedra"],free_edges=check["mesh"]["free_edges"],
            z_planes_mm=check["mesh"]["z_planes_mm"],s_real=check["s_real"],s_imag=check["s_imag"])
        if delta>tolerance:
            result["warnings"].append("Doubling the vertical resolution exceeded the complex S tolerance.")
    return result
