"""Standalone surface inspection for a tetrahedral conductor mesh."""
from pathlib import Path
import json
import meshio
import numpy as np


def boundary(tets, regions):
    """Remove interior faces within each region but retain layer/barrel interfaces."""
    f = tets[:,[[0,1,2],[0,1,3],[0,2,3],[1,2,3]]].reshape(-1,3)
    key = np.column_stack([np.repeat(regions,4),np.sort(f,axis=1)])
    _,indices,counts = np.unique(key,axis=0,return_index=True,return_counts=True)
    if counts.max()>2:
        raise ValueError("Nonmanifold tetrahedron interface.")
    keep=indices[counts==1]
    return f[keep],keep//4


def surface(mesh):
    tets=mesh.cells_dict["tetra"]
    data={k:v["tetra"] for k,v in mesh.cell_data_dict.items()}
    regions=data["region_id"].reshape(-1)
    faces,parent=boundary(tets,regions)
    ids,local=np.unique(faces.ravel(),return_inverse=True)
    if "voltage_V" not in mesh.point_data:
        ret=dict(p=mesh.points[ids].round(9).tolist(),f=local.reshape(-1,3).tolist(),
                 region=regions[parent].tolist(),mesh_only=True,elements=len(tets))
        if "steady_C" in mesh.point_data:
            ret["temperature"]=mesh.point_data["steady_C"].reshape(-1)[faces].mean(axis=1).round(6).tolist()
        return ret
    voltage=mesh.point_data["voltage_V"].reshape(-1)
    active=data["active"].reshape(-1)[parent].astype(bool)
    volts=np.where(active,np.mean(voltage[faces],axis=1),0)
    current=np.where(active,np.linalg.norm(data["J_A_per_m2"][parent],axis=1)/1e6,0)
    extra={}
    if "steady_C" in mesh.point_data:
        extra["temperature"]=mesh.point_data["steady_C"].reshape(-1)[faces].mean(axis=1).round(6).tolist()
    if "rho_ohm_m" in data:
        extra["resistivity"]=(data["rho_ohm_m"].reshape(-1)[parent]*1e9).round(7).tolist()
    return dict(p=mesh.points[ids].round(9).tolist(),f=local.reshape(-1,3).tolist(),
                region=regions[parent].tolist(),active=active.tolist(),
                voltage=volts.round(10).tolist(),current=current.round(7).tolist(),
                elements=len(tets),**extra)


def render(result,out):
    standalone=result.get("thermal_only",False)
    data=surface(meshio.read(out/("laminate.vtu" if standalone else "solid.vtu")))
    result["mesh"]["viewer_triangles"]=len(data["f"])
    data["regions"]=result["mesh"]["regions"]
    data["summary"]={k:v for k,v in result.items() if k in
                     ("thermal_only","load_V","loss_W","drop_V","checks","warnings","vias","loads","inventory","model","thermal")}
    template=Path(__file__).with_name("solid_view.html").read_text(encoding="utf-8")
    encoded=json.dumps(data,separators=(",",":"),allow_nan=False).replace("<","\\u003c")
    if not standalone and "thermal_tetrahedra" in result.get("thermal",{}):
        layers=surface(meshio.read(out/"laminate.vtu"))
        layers.update(regions=result["thermal"]["regions"],summary=data["summary"])
        view=json.dumps(layers,separators=(",",":"),allow_nan=False).replace("<","\\u003c")
        (out/"laminate.html").write_text(template.replace("__MESH__",view),encoding="utf8")
    (out/"report.html").write_text(template.replace("__MESH__",encoded),encoding="utf-8")
