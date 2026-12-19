"""Piecewise laminated rigid-flex strip with finite rotation and small strain."""
from pathlib import Path
import numpy as np
from . import circuit, report
from .board import _positive


def _laminate(region):
    width=_positive(region["width_mm"],"width")
    plies=region["layers"]
    if not plies or len({p["name"] for p in plies})!=len(plies):
        raise ValueError("Use nonempty layers with distinct names per region")
    t=np.array([_positive(p["thickness_mm"],"thickness") for p in plies])
    e=np.array([_positive(p["E_GPa"],"modulus")*1000 for p in plies])
    z=np.r_[0,t.cumsum()]
    centers=(z[:-1]+z[1:])/2
    neutral=float((e*t)@centers/sum(e*t))
    rigidity=float(width*e@(t**3/12+t*(centers-neutral)**2))
    return neutral,rigidity,z-neutral


def _rotate(ds,rigidity,force,moment):
    # The midpoint angle equals all earlier turns plus half the current turn.
    count=len(ds)
    A=np.tril(np.ones((count,count)))-.5*np.eye(count)
    k=rigidity/ds
    turn=np.zeros(count)
    for load in np.arange(1,17)/16:
        for _ in range(40):
            angle=A@turn
            tangent=np.column_stack((np.cos(angle),np.sin(angle)))
            normal=np.column_stack((-np.sin(angle),np.cos(angle)))
            jac=np.diag(k)+load*(A.T*(ds*(tangent@force)))@A
            error=k*turn-load*(moment+A.T@(ds*(normal@force)))
            try:
                update=np.linalg.solve(jac,error)
            except np.linalg.LinAlgError as exc:
                raise ValueError("Singular equilibrium") from exc
            if np.max(abs(update))<1e-12 and np.max(abs(error))<1e-8:
                if np.linalg.eigvalsh(jac)[0]<=0:
                    raise ValueError("Unstable equilibrium. Reduce compression.")
                break
            turn-=update/max(1,np.max(abs(A@update))/.3)
        else:
            raise ValueError("Reduce load or refine segments to reach equilibrium")
    if max(abs(turn))>.2:
        raise ValueError("Refine segments to resolve local rotation")
    return turn,np.vstack((np.zeros(2),np.cumsum(ds[:,None]*tangent,axis=0)))


def solve(spec,out=None):
    force=np.array(spec["tip_force_N"],float)
    moment=float(spec.get("tip_moment_Nmm",0))
    if force.shape!=(2,) or not np.isfinite(force).all() or not np.isfinite(moment):
        raise ValueError("Expected finite planar force and moment")
    regions=spec["regions"]
    if not regions or len({r["name"] for r in regions})!=len(regions):
        raise ValueError("Use unique region names")
    parts={}
    lengths=[]
    stiffness=[]
    spans={}
    for r in regions:
        name=r["name"]
        neutral,ei,z=_laminate(r)
        count=r["segments"]
        if type(count)!=int or count<2 or len(lengths)+count>400:
            raise ValueError("Use at least two segments per region, maximum 400 total")
        spans[name]=(slice(len(lengths),len(lengths)+count),z)
        lengths.extend([_positive(r["length_mm"],"length")/count]*count)
        stiffness.extend([ei]*count)
        parts[name]=dict(neutral_mm=neutral,EI_Nmm2=ei,layers={})
    ds=np.array(lengths)
    turns,xy=_rotate(ds,np.array(stiffness),force,moment)
    curvature=turns/ds
    worst=[]
    failures=0
    for r in regions:
        span,z=spans[r["name"]]
        for layer,lo,hi in zip(r["layers"],z,z[1:]):
            strains=-curvature[span,None]*[lo,hi]
            peak=float(abs(strains).max()*100)
            margin=_positive(layer["limit_percent"],"strain limit")-peak
            parts[r["name"]]["layers"][layer["name"]]=dict(peak_percent=peak,
                margin_percent=margin,min_percent=float(strains.min()*100),max_percent=float(strains.max()*100))
            failures+=int(margin<0)
            worst.append(peak)
    s=np.r_[0,ds.cumsum()]
    angle=np.rad2deg(np.r_[0,turns.cumsum()])
    result=dict(headline=f"{max(worst):.4g}% peak bending strain",peak_percent=max(worst),
                violations=failures,tip_x_mm=float(xy[-1,0]),tip_y_mm=float(xy[-1,1]),
                tip_deg=float(angle[-1]),regions=parts,assumptions=spec,
                warnings=["Inextensible planar cantilever, dead tip loads and small material strain. "
                          "No neutral-axis offset at junctions, axial strain, shear, contact, fatigue or local concentration. "
                          "Refine near interfaces and compare peak strain."])
    if out:
        root=Path(out)
        root.mkdir(exist_ok=True,parents=True)
        circuit._write(root/"sweep.csv",dict(arc_mm=s,x_mm=xy[:,0],y_mm=xy[:,1],angle_deg=angle))
        report.render(root/"report.html","Rigid-flex bending",result,[
            dict(name="Deformed position",x=s,xunit="arc mm",yunit="mm",lines={"x":xy[:,0],"y":xy[:,1]}),
            dict(name="Rotation",x=s,xunit="arc mm",yunit="deg",lines={"Angle":angle}),
            dict(name="Bending",x=s[1:]-ds/2,xunit="arc mm",yunit="1/mm",lines={"Curvature":curvature})])
    return result
