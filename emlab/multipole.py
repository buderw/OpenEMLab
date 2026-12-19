"""Low-order Laplace fast multipole solve for isolated spherical conductor arrays."""
from pathlib import Path
import csv
import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import LinearOperator,gmres
from .materials import _number
from . import report


def _operator(points,radii,depth,opening):
    # Use leaf coordinates to build occupied cube centers and parent maps.
    side=max(float(np.ptp(points,axis=0).max()),float(radii.max()))*(1+1e-10)
    lo=points.min(axis=0)
    levels=[]
    centers=[]
    for d in range(depth+1):
        step=side/2**d
        keys,idx=np.unique(np.floor((points-lo)/step),axis=0,return_inverse=True)
        levels.append(idx.ravel())
        centers.append(lo+(keys+.5)*step)
    # Last level holds individual monopoles rather than cubes.
    levels.append(np.arange(len(points)))
    centers.append(points)
    maps=[]
    couplings=[]
    near=np.zeros((1,2),int)
    interactions=0
    for level in range(1,len(levels)):
        child=levels[level]
        _,first=np.unique(child,return_index=True)
        parent=levels[level-1][first]
        count=len(parent)
        shift=centers[level]-centers[level-1][parent]
        # Linear local expansion translation. Transpose translates moments up.
        row=np.arange(4*count)
        mappings=np.concatenate([row,4*np.repeat(np.arange(count),3)])
        columns=np.r_[(4*parent[:,None]+np.arange(4)).ravel(),(4*parent[:,None]+np.arange(1,4)).ravel()]
        maps.append(coo_matrix((np.r_[np.ones(len(row)),shift.ravel()],(mappings,columns)),
                               shape=(4*count,4*len(centers[level-1]))).tocsr())
        # Expand only parent pairs not evaluated at a coarser level.
        children=[[] for _ in centers[level-1]]
        for i,p in enumerate(parent):
            children[p].append(i)
        if sum(len(children[i])*len(children[j]) for i,j in near)>1200000:
            raise ValueError("Excessive interaction list. Increase depth or reduce array.")
        pairs=np.asarray([(a,b) for i,j in near for a in children[i] for b in children[j]],int)
        i,j=pairs.T
        r=centers[level][i]-centers[level][j]
        dist=np.linalg.norm(r,axis=1)
        if level>depth:
            dist[i==j]=radii
            direct=coo_matrix((1/dist,(i,j)),shape=(count,count)).tocsr()
            break
        far=dist*opening>=np.sqrt(3)*side/2**level
        near=pairs[~far]
        i,j=pairs[far].T
        interactions+=len(i)
        if interactions>300000:
            raise ValueError("Reduce the number of occupied boxes.")
        # M2L block maps charge and dipole to potential and gradient.
        inv=1/dist[far]
        unit=r[far]*inv[:,None]
        block=np.empty((len(i),4,4))
        block[:,0,0]=inv
        block[:,0,1:]=unit*inv[:,None]**2
        block[:,1:,0]=-block[:,0,1:]
        block[:,1:,1:]=(np.eye(3)-3*unit[:,:,None]*unit[:,None,:])*inv[:,None,None]**3
        rows=(4*i[:,None]+np.arange(4)).repeat(4,axis=1)
        cols=np.tile(4*j[:,None]+np.arange(4),(1,4))
        couplings.append(coo_matrix((block.ravel(),(rows.ravel(),cols.ravel())),
                                     shape=(4*count,4*count)).tocsr())

    def apply(charge):
        source=np.zeros((len(points),4))
        source[:,0]=charge.ravel()
        current=source.ravel()
        potentials=[]
        for lift,interaction in zip(maps[:0:-1],couplings[::-1]):
            current=lift.T@current
            potentials.append(interaction@current)
        result=np.zeros(4)
        for step,local in zip(maps,reversed(potentials)):
            result=step@result+local
        return direct@charge.ravel()+(maps[-1]@result)[::4]
    return LinearOperator(direct.shape,matvec=apply,dtype=float),direct.nnz,interactions


def solve(spec,out=None):
    pts=[]
    radii=[]
    names=[]
    index=[]
    for group in spec["groups"]:
        name=group["name"]
        xyz=np.asarray(group["centers_mm"],float)
        if (not isinstance(name,str) or not name or name in names or xyz.ndim!=2 or xyz.shape[1]!=3
                or not len(xyz) or not np.isfinite(xyz).all()):
            raise ValueError("Use unique named groups with XYZ sphere centers.")
        pts.extend(xyz)
        radii.extend([_number(group,"radius_mm",minimum=1e-9)]*len(xyz))
        index.extend([len(names)]*len(xyz))
        names.append(name)
    if not 1<=len(names)<=8 or not 1<=len(pts)<=2048:
        raise ValueError("Use 1 to 8 groups and up to 2048 sphere centers.")
    pts=np.array(pts)
    radii=np.array(radii)
    if cKDTree(pts).query_pairs(2*radii.max()):
        raise ValueError("All separations must exceed twice the largest radius.")
    er=_number(spec,"er",1,minimum=1)
    opening=_number(spec,"opening",.65,minimum=.2,maximum=.85)
    depth=spec["depth"]
    if type(depth)!=int or not 1<=depth<=7:
        raise ValueError("Use 1 to 7 octree levels.")
    A,near,far=_operator(pts,radii,depth,opening)
    incidence=np.eye(len(names))[index]
    charges=[]
    for v in incidence.T:
        x,status=gmres(A,v,rtol=1e-10,maxiter=20)
        if status!=0:
            raise ValueError("Multipole solve did not converge.")
        charges.append(x)
    q=np.column_stack(charges)
    C=4*np.pi*8.8541878128e-12*er*1e9*incidence.T@q
    # Independent dense-kernel residual evaluation in bounded chunks.
    error=0.
    for a in range(0,len(pts),128):
        d=cdist(pts[a:a+128],pts)
        i=np.arange(len(d))
        d[i,a+i]=radii[a+i]
        error=max(error,float(abs((1/d)@q-incidence[a:a+128]).max()))
    warnings=["Single monopole per sphere, homogeneous dielectric and ideal group ties. No induced higher moments on each sphere.",
              "Direct residual checks tree approximation only. Compare against refined surface models for close spacing."]
    if error>.005:
        warnings.append("Potential residual above 0.5 percent of drive. Reduce opening.")
    result=dict(headline=f"{len(pts)} spheres, {far} far translations",spheres=len(pts),
                near_pairs=near,far_translations=far,max_direct_error_V=error,
                order=names,capacitance_pF=C.tolist(),warnings=warnings,assumptions=spec)
    if out:
        out=Path(out)
        out.mkdir(parents=True,exist_ok=True)
        with (out/"matrices.csv").open("w",newline="",encoding="utf8") as stream:
            w=csv.writer(stream)
            w.writerow(["group",*names])
            for name,row in zip(names,C):
                w.writerow([name,*row])
        report.render(out/"report.html","Multipole capacitance",result,[] if len(names)==1 else [
            dict(name="Maxwell capacitance",x=list(range(len(names))),xunit="group",yunit="pF",
                 lines=dict(zip(names,C)))])
    return result
