"""Capacitance of long touch strips with an air half-strip integral boundary."""
from pathlib import Path
import csv
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
from . import report
from .materials import _number

EPS0=8.8541878128e-12


def _exterior(x,modes):
    # Exact Fourier moments of piecewise linear traces. Each nonconstant
    # cosine mode continues into air as exp(-k*z), admittance k per epsilon.
    width=x[-1]
    k=np.arange(1,modes+1)[:,None]*(np.pi/width)
    a=k*x[:-1]
    b=k*x[1:]
    tilt=(np.cos(a)-np.cos(b))/(b-a)
    moments=np.zeros((modes,len(x)))
    moments[:,:-1]+=(tilt-np.sin(a))/k
    moments[:,1:]+=(np.sin(b)-tilt)/k
    return (moments.T*(2*k[:,0]/width))@moments


def _span(spec,width):
    pair=np.asarray(spec,float)
    if pair.shape!=(2,) or not 0<=pair[0]<pair[1]<=width:
        raise ValueError("Use an ordered interval inside the cell.")
    return pair


def _system(spec):
    width=_number(spec,"width_mm",minimum=1e-5)
    pitch=_number(spec,"pitch_mm",minimum=1e-6)
    finger=_span(spec["finger_mm"],width)
    strips=spec["strips"]
    if not isinstance(strips,dict) or not 1<=len(strips)<=12:
        raise ValueError("Supply 1 to 12 named strips.")
    spans=[_span(s,width) for s in strips.values()]
    for i,(a,b) in enumerate(spans):
        if any(a<=d and b>=c for c,d in spans[:i]):
            raise ValueError("Distinct strips require positive gaps.")
    edges=np.unique(np.r_[0,width,finger,np.ravel(spans)])
    counts=np.ceil(np.diff(edges)/pitch)
    if counts.sum()>384:
        raise ValueError("Use at most 384 horizontal cells.")
    x=np.concatenate([np.linspace(a,b,int(n),endpoint=False) for a,b,n in zip(edges,edges[1:],counts)]+[[width]])
    modes=spec.get("modes",4*len(x))
    if type(modes)!=int or not 1<=modes<=4096:
        raise ValueError("Use 1 to 4096 exterior modes.")
    # Rectangles split diagonally. Axis-aligned right triangle energies
    # reduce to their two leg contributions with zero diagonal coupling.
    base,cover=spec["base"],spec["cover"]
    dx=np.diff(x)
    ids=[]
    conduct=[]
    start=0
    for layer in [base,cover]:
        thick=_number(layer,"thickness_mm",minimum=1e-6)
        er=_number(layer,"er",minimum=1)
        count=int(np.ceil(thick/pitch))
        if (start+count+1)*len(x)>30000:
            raise ValueError("Reduce mesh size.")
        dz=thick/count
        a=(np.arange(start,start+count)[:,None]*len(x)+np.arange(len(dx))).ravel()
        b=a+len(x)
        for u,v,g in [(a,a+1,dz/dx),(b,b+1,dz/dx),(a,b,dx/dz),(a+1,b+1,dx/dz)]:
            ids.append((u,v))
            conduct.append(er*.5*np.tile(g,count))
        start+=count
        if layer is base:
            electrode_row=start
    n=(start+1)*len(x)
    lower=np.arange(len(x))
    upper=n-len(x)+lower
    groups=[electrode_row*len(x)+np.flatnonzero((x>=a)&(x<=b)) for a,b in spans]
    pin=upper[(x>=finger[0])&(x<=finger[1])]
    u,v=np.hstack(ids)
    g=np.concatenate(conduct)
    B=_exterior(x,modes)
    face_i,face_j=np.meshgrid(upper,upper,indexing="ij")
    mat=coo_matrix((np.r_[g,g,-g,-g,B.ravel()],
                    (np.r_[u,v,u,v,face_i.ravel()],np.r_[u,v,v,u,face_j.ravel()])),shape=(n,n)).tocsr()
    return mat,lower,groups,pin,modes


def _matrix(mat,lower,groups,length):
    n=mat.shape[0]
    values=np.zeros((n,len(groups)))
    for j,group in enumerate(groups):
        values[group,j]=1
    free=~values.any(axis=1)
    free[lower]=False
    rhs=-(mat@values)[free]
    values[free]=splu(mat[free][:,free].tocsc()).solve(rhs)
    charges=(mat@values)*EPS0*length*1e12
    return np.array([charges[group].sum(axis=0) for group in groups])


def solve(spec,out=None):
    mat,lower,groups,pin,modes=_system(spec)
    length=_number(spec,"length_mm",minimum=1e-6)*.001
    bare=_matrix(mat,lower,groups,length)
    all_ports=_matrix(mat,lower,groups+[pin],length)
    touched=all_ports[:-1,:-1]
    names=list(spec["strips"])
    delta=touched-bare
    error=float(max(abs(bare-bare.T).max(),abs(all_ports-all_ports.T).max()))
    result=dict(headline=f"{np.diag(delta).max():.4g} pF peak self change",
                max_self_change_pF=float(np.diag(delta).max()),nodes=mat.shape[0],modes=modes,
                strip_order=names,bare_pF=bare.tolist(),touched_pF=touched.tolist(),
                delta_pF=delta.tolist(),finger_coupling_pF=(-all_ports[-1,:-1]).tolist(),
                reciprocity_error_pF=error,assumptions=spec,
                warnings=["Mirror sidewalls, grounded backing and an ideal grounded touch strip at the cover surface.",
                          "Invariant cross section. No end effects, body impedance, frequency dependence or finite electrode thickness.",
                          "Refine pitch and exterior modes independently before relying on small differences."])
    if out:
        out=Path(out)
        out.mkdir(exist_ok=True,parents=True)
        with (out/"matrices.csv").open("w",newline="",encoding="utf8") as stream:
            writer=csv.writer(stream)
            writer.writerow(["row","column","bare_pF","touched_pF","delta_pF"])
            for (i,j),v in np.ndenumerate(delta):
                writer.writerow([names[i],names[j],bare[i,j],touched[i,j],v])
        charts=[] if len(names)<2 else [
            dict(name="Self capacitance",x=list(range(len(names))),xunit="strip",yunit="pF",
                 lines={"Bare":np.diag(bare),"Touched":np.diag(touched)}),
            dict(name="Change in Maxwell matrix",x=list(range(len(names))),xunit="strip",yunit="pF",
                 lines=dict(zip(names,delta)))]
        report.render(out/"report.html","Touch strip unit cell",result,charts)
    return result
