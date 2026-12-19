"""Conforming box assemblies with linear tetrahedral steady heat conduction."""
from itertools import permutations
from pathlib import Path

import meshio
import numpy as np
import sexpdata
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

from . import report
from .board import _get, _items, _positive, _value, _xy


def _vector(data, positive=False):
    if not isinstance(data, list) or len(data)!=3 or not all(type(x) in (int,float) for x in data):
        raise ValueError("Expected three coordinates")
    a=np.array(data,float)
    if not np.isfinite(a).all() or (positive and min(a)<=0):
        raise ValueError("Check coordinates and dimensions")
    return a


def _boxes(spec):
    root=sexpdata.loads(Path(spec["board"]).read_text(encoding="utf-8-sig"))
    edge=[obj for obj in root[1:] if isinstance(obj,list) and _value(obj,"layer")=="Edge.Cuts"]
    if len(edge)!=1 or str(edge[0][0])!="gr_rect":
        raise ValueError("Use a single rectangular board outline")
    a,b=_xy(edge[0],"start"),_xy(edge[0],"end")
    thick=_positive(_value(_get(root,"general"),"thickness"),"board thickness")
    origin=[*np.minimum(a,b),0]
    dims=[*abs(np.subtract(a,b)),thick]
    boxes={}
    edits=spec.get("edits",{})

    def add(name,settings,low,size):
        if not name or name in boxes:
            raise ValueError("Expected unique solid names")
        edit=edits.get(name,{})
        if set(edit)-{"size_mm","move_mm"} or (name=="PCB" and edit):
            raise ValueError("Edit body positions or sizes only")
        lo=np.round(np.asarray(low)+_vector(edit.get("move_mm",[0,0,0])),8)
        extent=_vector(edit.get("size_mm",list(map(float,size))),True)
        hi=np.round(lo+extent,8)
        if not np.isfinite(lo).all() or np.min(hi-lo)<1e-6:
            raise ValueError("Invalid box geometry")
        for other,(x,y,*_) in boxes.items():
            overlap=np.minimum(hi,y)-np.maximum(lo,x)
            if min(overlap)>0:
                raise ValueError(f"Interference between {other} and {name}, {np.prod(overlap):g} mm3")
            if min(overlap)==0 and np.count_nonzero(overlap==0)>1:
                raise ValueError("Avoid isolated edge or corner contact")
        power=settings.get("power_W",0.)
        if type(power) not in (int,float) or power<0 or not np.isfinite(power):
            raise ValueError("Invalid power")
        boxes[name]=(lo,hi,_positive(settings["k_W_mK"],"conductivity"),power,
                     _positive(settings.get("pitch_mm",spec["pitch_mm"]),"pitch"))

    add("PCB",spec["substrate"],origin,dims)
    parts=spec["components"]
    skipped=[]
    for fp in _items(root,"footprint"):
        ref=next((item[2] for item in _items(fp,"property") if item[1]=="Reference"),None)
        if ref not in parts:
            skipped.append(ref)
            continue
        settings=parts[ref]
        at=_get(fp,"at")
        angle=float(at[3]) if len(at)>3 else 0.
        layer=_value(fp,"layer")
        if angle%90 or layer not in ("F.Cu","B.Cu"):
            raise ValueError("Components require orthogonal placement on an outer layer")
        if "size_mm" in settings:
            w,d,h=_vector(settings["size_mm"],True)
            offset=np.zeros(2)
        else:
            fab=[r for r in _items(fp,"fp_rect") if _value(r,"layer")==layer[0]+".Fab"]
            if len(fab)!=1:
                raise ValueError("Provide size_mm or one Fab rectangle with height_mm")
            x,y=_xy(fab[0],"start"),_xy(fab[0],"end")
            offset=np.add(x,y)/2
            w,d=abs(np.subtract(x,y))
            h=_positive(settings["height_mm"],"height")
        for _ in range(int(angle//90)%4):
            offset=np.array([offset[1],-offset[0]])
            w,d=d,w
        center=np.array(_xy(fp,"at"))+offset
        add(ref,settings,[*(center-[w/2,d/2]),thick if layer=="F.Cu" else -h],[w,d,h])
    if set(parts)-(boxes.keys()-{"PCB"}):
        raise ValueError("Missing component reference")
    for part in spec.get("solids",[]):
        add(part["name"],part,_vector(part["origin_mm"]),_vector(part["size_mm"],True))
    if set(edits)-boxes.keys():
        raise ValueError("Unknown edit target")
    return boxes,skipped


def _mesh(boxes):
    axes=[]
    for dim in range(3):
        planes=np.unique([p[dim] for a,b,*_ in boxes.values() for p in (a,b)])
        grid=[]
        for start,stop in zip(planes[:-1],planes[1:]):
            pitch=min((p for a,b,k,q,p in boxes.values() if a[dim]<=start< b[dim]),default=stop-start)
            if (stop-start)/pitch>10000:
                raise ValueError("Increase pitch")
            grid.extend(np.linspace(start,stop,int(np.ceil((stop-start)/pitch)),endpoint=False))
        axes.append(np.array([*grid,planes[-1]]))
    offsets=np.array([np.vstack((np.zeros(3,int),np.eye(3,dtype=int)[list(order)].cumsum(axis=0)))
                      for order in permutations(range(3))])
    cells=[]
    labels=[]
    for i,(a,b,*_) in enumerate(boxes.values()):
        indices=[np.where((v>=lo)&(v<hi))[0] for v,lo,hi in zip(axes,a,b)]
        count=6*np.prod([len(v) for v in indices],dtype=float)
        if len(labels)+count>60000:
            raise ValueError("Increase pitch to stay below 60000 tetrahedra")
        base=np.stack(np.meshgrid(*indices,indexing="ij"),axis=-1).reshape(-1,1,1,3)
        cells.append((base+offsets).reshape(-1,3))
        labels.extend([i]*int(count))
    ijk,t=np.unique(np.vstack(cells),axis=0,return_inverse=True)
    return np.column_stack([axis[j] for axis,j in zip(axes,ijk.T)]),t.reshape(-1,4),np.array(labels)


def solve(spec,out=None):
    boxes,skipped=_boxes(spec)
    film=_positive(spec["film_W_m2K"],"film")
    ambient=float(spec["ambient_C"])
    if not np.isfinite(ambient):
        raise ValueError("Invalid ambient")
    points,t,ids=_mesh(boxes)
    materials=np.array([r[2] for r in boxes.values()])
    power=np.array([r[3] for r in boxes.values()])
    temp,totals,area,error,delta,_=_thermal(points,t,ids,materials,power,film,ambient)
    parts={}
    for i,(name,(lo,hi,*_)) in enumerate(boxes.items()):
        parts[name]=dict(id=i,origin_mm=lo.tolist(),size_mm=(hi-lo).tolist(),
                         volume_mm3=float(totals[i]*1e9),peak_C=float(temp[t[ids==i]].max()))
    warnings=["Axis-aligned homogeneous boxes with perfect face contact and lumped film on every exterior face. "
              "No drills, pads, traces, enclosure flow or radiation. Check mesh convergence."]
    if skipped:
        warnings.append("Unmodeled footprints: "+", ".join(map(str,skipped)))
    result=dict(headline=f"{temp.max():.3f} C peak assembly temperature",peak_C=float(temp.max()),
                power_W=float(power.sum()),balance_W=error,exposed_mm2=float(area.sum()*1e6),
                tetrahedra=len(t),parts=parts,warnings=warnings,assumptions=spec)
    if out:
        root=Path(out)
        root.mkdir(exist_ok=True,parents=True)
        flip=np.linalg.det(delta)<0
        t[flip]=t[flip][:,[0,2,1,3]]
        meshio.write_points_cells(root/"assembly.vtu",points,[("tetra",t)],point_data={"temperature_C":temp},
                                  cell_data={"part_id":[ids],"k_W_mK":[materials[ids]]})
        report.render(root/"report.html","Populated assembly heat",result,[
            dict(name="Peak by part",x=list(range(len(parts))),xunit="part ID",yunit="C",
                 lines={"Peak":[p["peak_C"] for p in parts.values()]})])
    return result


def _thermal(points,t,ids,materials,power,film,ambient,*,operator=False):
    """Linear tetrahedra in mm, uniform volume generation and lumped exterior film."""
    xyz=points*.001
    delta=xyz[t[:,1:]]-xyz[t[:,0,None]]
    volume=abs(np.linalg.det(delta))/6
    grad=np.linalg.inv(delta)
    grad=np.concatenate((-grad.sum(axis=2,keepdims=True),grad),axis=2)
    conductivity=materials[ids]
    weights=conductivity*volume
    local=(grad.transpose(0,2,1)@grad)*weights[:,None,None]
    totals=np.bincount(ids,weights=volume)
    rhs=np.bincount(t.ravel(),np.repeat(volume*(power/totals)[ids]/4,4))
    # Shared triangular faces are internal bonded interfaces.
    faces,count=np.unique(np.sort(t[:,[[0,1,2],[0,1,3],[0,2,3],[1,2,3]]].reshape(-1,3),axis=1),
                          axis=0,return_counts=True)
    faces=faces[count==1]
    a,b,c=xyz[faces].transpose(1,0,2)
    area=np.linalg.norm(np.cross(b-a,c-a),axis=1)/2
    sink=film*np.bincount(faces.ravel(),np.repeat(area/3,3),minlength=len(points))
    conduct=coo_matrix((local.ravel(),(t.repeat(4,axis=1).ravel(),np.tile(t,(1,4)).ravel())),
                       shape=(len(points),)*2).tocsr()
    conduct.setdiag(conduct.diagonal()+sink)
    if operator:
        return conduct,volume,totals
    rise=spsolve(conduct,rhs)
    error=float(sink@rise-power.sum())
    if not np.isfinite(error) or abs(error)>1e-7*max(1,power.sum()):
        raise ValueError("Heat balance failed")
    temp=rise+ambient
    return temp,totals,area,error,delta,faces
