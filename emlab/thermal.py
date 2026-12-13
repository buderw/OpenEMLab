"""One-way heat transfer on copper solids. SI units except coordinates and temperatures."""
import csv
from pathlib import Path
import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import splu
from scipy.sparse.csgraph import connected_components
from .solid import _basis, _matrix
from .solid_view import boundary
from .board import _positive


def conduct(points,tets,power,settings,anchors):
    xyz=np.asarray(points,float)
    cells=np.asarray(tets).copy()
    power=np.asarray(power,float)
    n=len(xyz)
    if power.shape!=(len(cells),) or not np.isfinite(power).all() or np.any(power<0):
        raise ValueError("Need nonnegative loss in watts per tetrahedron.")
    k=_positive(settings["conductivity_W_mK"],"copper conductivity")
    ambient=float(settings["ambient_C"])
    h=float(settings.get("effective_h_W_m2K",0))
    if not np.isfinite([ambient,h]).all() or ambient<=-273.15 or h<0:
        raise ValueError("Check ambient temperature and effective film coefficient.")
    grad,vol=_basis(xyz,cells)
    K,_=_matrix(np.arange(n),{},cells,grad,vol,1/k,{})
    def lump(q):
        return np.bincount(cells.ravel(),np.repeat(q/4,4),minlength=n)
    heat=lump(power)
    film=np.zeros(n)
    if h:
        exterior,_=boundary(cells,np.zeros(len(cells),dtype=int))
        a,b,c=xyz[exterior].transpose(1,0,2)
        areas=np.linalg.norm(np.cross(b-a,c-a),axis=1)*.5e-6
        film=np.bincount(exterior.ravel(),np.repeat(h*areas/3,3),minlength=n)
    fixed=np.asarray(anchors,bool)
    count,labels=connected_components(K,directed=False)
    if len(np.unique(labels[fixed|(film>0)]))!=count:
        raise ValueError("Each conductor requires a fixed ambient terminal or positive effective film coefficient.")
    free=~fixed
    if not free.any():
        raise ValueError("All nodes fixed. Leave interior thermal nodes free.")
    A=K+diags(film)
    base=A[free][:,free].tocsc()
    rise=np.zeros(n)
    rise[free]=splu(base).solve(heat[free])
    film_W=float(film@rise)
    clamp_W=float((heat-A@rise)[fixed].sum())
    error=abs(power.sum()-film_W-clamp_W)/max(float(power.sum()),1e-15)
    if not np.isfinite(rise).all() or error>1e-5:
        raise ValueError("Thermal balance failed. Check mesh conditioning and cooling paths.")
    peak=int(rise.argmax())
    result=dict(steady_peak_C=float(ambient+rise[peak]),peak_xyz_mm=xyz[peak].tolist(),
                copper_heat_W=float(power.sum()),film_heat_W=film_W,anchor_heat_W=clamp_W,
                relative_heat_balance=float(error),settings=settings)
    history=[]
    if "transient" in settings:
        time=settings["transient"]
        dt=_positive(time["dt_s"],"time step")
        steps=time["steps"]
        if type(steps)!=int or not 1<=steps<=2000:
            raise ValueError("Use 1 to 2000 thermal steps.")
        cap=lump(vol*_positive(time["volumetric_heat_capacity_J_m3K"],"volumetric heat capacity"))
        factor=splu((base+diags(cap[free]/dt)).tocsc())
        u=np.zeros(n)
        history=[(0.,ambient,ambient)]
        for i in range(steps):
            u[free]=factor.solve(heat[free]+cap[free]*u[free]/dt)
            history.append(((i+1)*dt,ambient+float(u.max()),ambient+float(u[peak])))
        result.update(end_time_s=history[-1][0],end_peak_C=history[-1][1])
    return ambient+rise,result,history


def attach(spec,out,result):
    import meshio
    path=Path(out)/"solid.vtu"
    settings=spec["thermal"]
    data=meshio.read(path)
    terminals=result["mesh"]["terminal_ids"]
    fixed=settings.get("ambient_terminals",[])
    if not set(fixed)<=set(terminals):
        raise ValueError("Unknown ambient terminal.")
    anchors=np.isin(data.point_data["terminal_id"],[terminals[t] for t in fixed])
    temp,summary,history=conduct(data.points,data.cells_dict["tetra"],
        data.cell_data_dict["loss_W"]["tetra"].reshape(-1),settings,anchors)
    data.point_data["steady_C"]=temp
    data.write(path)
    if history:
        with (Path(out)/"thermal.csv").open("w",newline="") as stream:
            writer=csv.writer(stream)
            writer.writerow(["time_s","peak_C","steady_hotspot_C"])
            writer.writerows(history)
    result["thermal"]=summary
    result["warnings"].append("One-way copper-only heat model with fixed electrical loss. Effective film applies on every exterior copper face including buried surfaces. No laminate, package, contact heating, airflow or temperature feedback.")
