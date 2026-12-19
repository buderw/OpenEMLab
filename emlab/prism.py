"""Conformal six-node wedge DC conduction and one-way thermal coupling."""
from pathlib import Path
import numpy as np
import meshio
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from scipy.sparse.csgraph import connected_components
from scipy.spatial import Delaunay
from . import report
from .materials import _number


def _plan(spec):
    size=np.array(spec["size_mm"],float)
    if size.shape!=(2,) or not np.isfinite(size).all() or min(size)<=0:
        raise ValueError("Use two positive dimensions.")
    layers=spec["layers"]
    if not 1<=len(layers)<=32:
        raise ValueError("Use 1 to 32 layers.")
    regions=[]
    names=set()
    for i,layer in enumerate(layers):
        name=layer["name"]
        if not isinstance(name,str) or not name or name in names:
            raise ValueError("Use distinct layer names.")
        names.add(name)
        regions.append((i,layer,np.r_[0,0,size]))
        local=[]
        for patch in layer.get("patches",[]):
            r=np.asarray(patch["bounds_mm"],float)
            if (r.shape!=(4,) or not np.isfinite(r).all() or np.any(r[:2]<0)
                    or np.any(r[2:]>size) or np.any(r[:2]>=r[2:])):
                raise ValueError("Patch outside layer or invalid.")
            if any(np.all(np.minimum(r[2:],s[2:])>np.maximum(r[:2],s[:2])) for s in local):
                raise ValueError("Patches overlap.")
            local.append(r)
            regions.append((i,patch,r))
    if len(regions)>96:
        raise ValueError("Reduce region count.")
    rect=np.stack([r for _,_,r in regions])
    x,y=[np.unique(rect[:,i::2]) for i in range(2)]
    if len(x)*len(y)>1500:
        raise ValueError("Too many patch edges.")
    pitch=np.full((len(x)-1,len(y)-1),_number(spec,"pitch_mm",minimum=1e-6))
    ids=np.empty((len(layers),*pitch.shape),int)
    for j,(i,cfg,r) in enumerate(regions):
        a,b=x.searchsorted(r[::2])
        c,d=y.searchsorted(r[1::2])
        ids[i,a:b,c:d]=j
        if "pitch_mm" in cfg:
            pitch[a:b,c:d]=np.minimum(pitch[a:b,c:d],_number(cfg,"pitch_mm",minimum=1e-6))
    # Triangulate tiles separately. A shared edge gets the finer subdivision.
    nx=np.ceil(np.diff(x)[:,None]/pitch)
    ny=np.ceil(np.diff(y)[None,:]/pitch)
    if (nx*ny).sum()>12000:
        raise ValueError("Increase pitch.")
    triangles=[]
    tags=[]
    for i,j in np.ndindex(pitch.shape):
        a,b=x[i:i+2]
        c,d=y[j:j+2]
        xx=np.linspace(a,b,int(nx[i,j])+1)
        yy=np.linspace(c,d,int(ny[i,j])+1)
        points=[(u,v) for u in xx[1:-1] for v in yy[1:-1]]
        for edge,v in enumerate((c,d),j):
            count=int(max(nx[i,max(0,edge-1):edge+1]))
            points.extend((u,v) for u in np.linspace(a,b,count+1))
        for edge,u in enumerate((a,b),i):
            count=int(max(ny[max(0,edge-1):edge+1,j]))
            points.extend((u,v) for v in np.linspace(c,d,count+1)[1:-1])
        p=np.array(points)
        tri=Delaunay((p-[a,c])/[b-a,d-c]).simplices
        if len(np.unique(tri))!=len(p):
            raise ValueError("Degenerate tile. Check coordinates.")
        triangles.append(p[tri])
        tags.append(np.repeat(ids[:,i,j,None],len(tri),axis=1))
    return np.concatenate(triangles),np.hstack(tags),regions


def _mesh(spec):
    triangles,ids,regions=_plan(spec)
    z=0.
    points=[]
    tags=[]
    total=0
    for i,layer in enumerate(spec["layers"]):
        count=layer["slices"]
        if type(count)!=int or count<1 or total+count*len(triangles)>32000:
            raise ValueError("Use positive integer slices and at most 32000 prisms.")
        total+=count*len(triangles)
        levels=np.linspace(z,z+_number(layer,"thickness_mm",minimum=1e-6),count+1)
        for a,b in zip(levels,levels[1:]):
            cell=np.empty((len(triangles),6,3))
            cell[:,:,:2]=np.tile(triangles,(1,2,1))
            cell[:,:,2]=[a]*3+[b]*3
            points.append(cell)
            tags.append(ids[i])
        z=levels[-1]
    xyz,cells=np.unique(np.vstack(points).reshape(-1,3),axis=0,return_inverse=True)
    if len(xyz)>16000:
        raise ValueError("Increase pitch to stay below 16000 nodes.")
    return xyz,cells.reshape(-1,6),np.concatenate(tags),regions


def _wedge(pt):
    # Tensor product of linear triangle and linear interval. Exact stiffness.
    edges=pt[:,1:3,:2]-pt[:,0:1,:2]
    h=pt[:,3,2]-pt[:,0,2]
    volume=.5*np.linalg.det(edges)*h
    if min(volume)<=0:
        raise ValueError("Nonpositive prism volume.")
    grad=np.linalg.inv(edges)
    grad=np.concatenate([-grad.sum(axis=2,keepdims=True),grad],axis=2)
    planar=grad.transpose(0,2,1)@grad
    mz=(np.eye(2)+1)/6
    dz=np.array([[1,-1],[-1,1]])
    mt=(np.eye(3)+1)/12
    matrix=np.einsum("ij,nkl->nikjl",mz,planar).reshape(-1,6,6)
    matrix+=np.kron(dz,mt)/h[:,None,None]**2
    return matrix*volume[:,None,None],volume


def _skin(cells):
    surfaces=[]
    for faces in ([[0,2,1],[3,4,5]],[[0,1,4,3],[1,2,5,4],[2,0,3,5]]):
        f=cells[:,faces].reshape(-1,len(faces[0]))
        _,first,count=np.unique(np.sort(f,axis=1),axis=0,return_index=True,return_counts=True)
        if max(count)>2:
            raise ValueError("Nonmanifold mesh.")
        surfaces.append(f[first[count==1]])
    return surfaces


def solve(spec,out=None):
    xyz,cells,idx,regions=_mesh(spec)
    K,volume=_wedge(xyz[cells]*.001)
    n=len(xyz)
    base=_number(spec,"base_C",minimum=-273.15)
    current=_number(spec,"current_A")
    sigma=np.array([_number(r,"sigma_S_m") for _,r,_ in regions])[idx]
    k=np.array([_number(r,"k_W_mK",minimum=1e-9) for _,r,_ in regions])[idx]
    power=np.array([_number(r,"power_W",0) for _,r,_ in regions])
    totals=np.bincount(idx,weights=volume,minlength=len(regions))
    if np.any((totals==0)&(power>0)):
        raise ValueError("Power assigned to a fully replaced region.")
    external=power[idx]*volume/totals[idx]
    bottom=xyz[:,2]==0
    top=xyz[:,2]==xyz[:,2].max()

    def assemble(prop):
        return coo_matrix(((K*prop[:,None,None]).ravel(),
            (cells.repeat(6,axis=1).ravel(),np.tile(cells,(1,6)).ravel())),shape=(n,n)).tocsr()

    conduct=assemble(sigma)
    conduct.eliminate_zeros()
    _,groups=connected_components(conduct,directed=False)
    through=np.intersect1d(groups[top],groups[bottom])
    active=np.isin(groups,through)
    if current and not through.size:
        raise ValueError("No conductive path between terminals.")
    free=active&~top&~bottom
    volts=np.zeros(n)
    heating=np.zeros(len(cells))
    resistance=None
    if through.size:
        volts[active&top]=1
        if free.any():
            volts[free]=spsolve(conduct[free][:,free],-(conduct@volts)[free])
        resistance=1/float((conduct@volts)[top].sum())
        volts*=current*resistance
        # Field differences avoid cancellation of constant-potential offsets.
        v=volts[cells]-volts[cells[:,0],None]
        heating=sigma*np.einsum("ni,nij,nj->n",v,K,v)
        if not np.isclose(heating.sum(),current**2*resistance,rtol=1e-7,atol=1e-14):
            raise ValueError("Electrical balance failed.")
    thermal=assemble(k)
    rhs=np.bincount(cells.ravel(),weights=np.repeat((external+heating)/6,6))
    rise=np.zeros(n)
    rise[~bottom]=spsolve(thermal[~bottom][:,~bottom],rhs[~bottom])
    error=float((rhs-thermal@rise)[bottom].sum()-rhs.sum())
    if not np.isfinite(error) or abs(error)>1e-7*max(1,rhs.sum()):
        raise ValueError("Thermal balance failed.")
    temp=base+rise
    layers={}
    layer_id=np.array([i for i,_,_ in regions])[idx]
    for i,layer in enumerate(spec["layers"]):
        m=layer_id==i
        layers[layer["name"]]=dict(peak_C=float(temp[cells[m]].max()),joule_W=float(heating[m].sum()),
                                   applied_W=float(external[m].sum()),volume_mm3=float(volume[m].sum()*1e9))
    result=dict(headline=f"{temp.max():.4g} C peak package temperature",peak_C=float(temp.max()),
                resistance_ohm=resistance,joule_W=float(heating.sum()),applied_W=float(external.sum()),
                balance_W=error,prisms=len(cells),nodes=n,layers=layers,assumptions=spec,
                warnings=["Ideal full-face electrodes. Voltage is meaningful only on active paths.",
                          "Fixed base temperature, other faces insulated. Constant properties, perfect interfaces and cell-averaged Joule heating."])
    if out:
        out=Path(out)
        out.mkdir(exist_ok=True,parents=True)
        field=dict(temperature_C=temp,voltage_V=volts,active=active.astype(int))
        meshio.write_points_cells(out/"prism.vtu",xyz,[("wedge",cells)],point_data=field,
                                  cell_data=dict(layer=[layer_id],region=[idx],joule_W=[heating],applied_W=[external]))
        tri,quad=_skin(cells)
        used=np.unique(np.r_[tri.ravel(),quad.ravel()])
        meshio.write_points_cells(out/"surface.vtu",xyz[used],[("triangle",used.searchsorted(tri)),("quad",used.searchsorted(quad))],
                                  point_data={key:v[used] for key,v in field.items()})
        report.render(out/"report.html","Prismatic package analysis",result,[
            dict(name=label,x=list(range(len(layers))),xunit="layer",yunit=unit,
                 lines={label:[v[key] for v in layers.values()]})
            for label,key,unit in [("Peak temperature","peak_C","C"),("Joule heat","joule_W","W")]])
    return result
