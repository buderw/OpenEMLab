"""Thermal solve on a single watertight OpenCASCADE body."""
from pathlib import Path

import meshio
import numpy as np

from . import assembly3d, report, unstructured
from .materials import _number


def _build(g, path, pitch, regions):
    g.option.setNumber("General.Terminal",0)
    g.option.setNumber("General.NumThreads",1)
    g.option.setString("Geometry.OCCTargetUnit","MM")
    g.model.add("body")
    occ=g.model.occ
    source=occ.importShapes(str(path))
    sewn=False
    if source and all(dim==2 for dim,_ in source):
        occ.healShapes(tolerance=1e-6)
        sewn=True
    elif len(source)!=1 or source[0][0]!=3:
        raise ValueError("Use one solid or a closed shell.")
    occ.synchronize()
    solids=g.model.getEntities(3)
    if len(solids)!=1:
        raise ValueError("Expected one watertight CAD solid after sewing.")
    boundary=g.model.getBoundary(solids,oriented=False)
    if set(boundary)!=set(g.model.getEntities(2)) or g.model.getBoundary(boundary):
        raise ValueError("CAD solid has loose or open surfaces.")
    mass=occ.getMass(*solids[0])
    if not np.isfinite(mass) or mass<=0:
        raise ValueError("Invalid CAD volume.")
    g.option.setNumber("Mesh.MeshSizeMax",pitch)
    g.option.setNumber("Mesh.MeshSizeExtendFromBoundary",0)
    g.option.setNumber("Mesh.MeshSizeFromPoints",0)
    g.option.setNumber("Mesh.MeshSizeFromCurvature",18)
    field=g.model.mesh.field
    balls=[]
    minimum=pitch
    if len(regions)>16:
        raise ValueError("Use at most 16 refinement regions.")
    for region in regions:
        center=assembly3d._vector(region["center_mm"])
        local=_number(region,"pitch_mm",minimum=1e-6,maximum=pitch)
        minimum=min(minimum,local)
        ball=field.add("Ball")
        for axis,x in zip("XYZ",center):
            field.setNumber(ball,axis+"Center",x)
        field.setNumber(ball,"Radius",_number(region,"radius_mm",minimum=1e-6))
        field.setNumber(ball,"VIn",local)
        field.setNumber(ball,"VOut",pitch)
        balls.append(ball)
    if mass/minimum**3>20000:
        raise ValueError("Increase mesh pitch relative to the CAD body.")
    g.option.setNumber("Mesh.MeshSizeMin",minimum*.25)
    if balls:
        combined=field.add("Min")
        field.setNumbers(combined,"FieldsList",balls)
        field.setAsBackgroundMesh(combined)
    g.model.mesh.generate(3)
    tags,coords,_=g.model.mesh.getNodes()
    types,_,elements=g.model.mesh.getElements(3)
    if list(types)!=[4] or not 1<=len(elements[0])//4<=60000:
        raise ValueError("Use 1 to 60000 linear tetrahedra. Adjust pitch.")
    unique,inv=np.unique(elements[0],return_inverse=True)
    order=np.argsort(tags)
    points=coords.reshape(-1,3)[order[np.searchsorted(tags[order],unique)]]
    return points,inv.reshape(-1,4),mass,sewn


def _mesh(spec):
    path=Path(spec["file"])
    if path.suffix.lower() not in (".step",".stp",".igs",".iges"):
        raise ValueError("Choose a STEP or IGES file.")
    pitch=_number(spec,"pitch_mm",minimum=1e-6)
    try:
        import gmsh
    except (ImportError,OSError) as exc:
        raise ValueError("Install gmsh==4.15.2 with its runtime libraries for CAD import.") from exc
    with unstructured._lock:
        if gmsh.isInitialized():
            raise ValueError("Use a separate process from an active Gmsh session.")
        gmsh.initialize(readConfigFiles=False,interruptible=False)
        try:
            return _build(gmsh,path,pitch,spec.get("refine",[]))
        except Exception as exc:
            raise ValueError(f"CAD import or meshing failed - {exc}") from exc
        finally:
            gmsh.finalize()


def solve(spec,out=None):
    ambient=_number(spec,"ambient_C",minimum=-273.15)
    film=_number(spec,"film_W_m2K",minimum=1e-9)
    k=_number(spec["material"],"k_W_mK",minimum=1e-9)
    power=_number(spec["material"],"power_W")
    points,t,mass,sewn=_mesh(spec)
    temp,volumes,area,error,delta,faces=assembly3d._thermal(
        points,t,np.zeros(len(t),int),np.array([k]),np.array([power]),film,ambient)
    volume=float(volumes[0]*1e9)
    mismatch=abs(volume/mass-1)
    if mismatch>.05:
        raise ValueError("CAD volume mismatch exceeds 5%. Refine or inspect the body.")
    warnings=["Single isotropic body, uniform heat density, prescribed film on every exposed face including cavities. Verify mesh convergence."]
    if sewn:
        warnings.append("Imported surfaces were sewn into one solid. Check volume and dimensions.")
    if mismatch>.005:
        warnings.append("Volume differs from CAD by over 0.5%. Resolve small features with a finer pitch.")
    result=dict(headline=f"{temp.max():.3f} C peak CAD temperature",peak_C=float(temp.max()),
                power_W=power,balance_W=error,exposed_mm2=float(area.sum()*1e6),
                tetrahedra=len(t),cad_volume_mm3=mass,mesh_volume_mm3=volume,
                relative_volume_error=mismatch,sewn=sewn,assumptions=spec,warnings=warnings)
    if out:
        root=Path(out)
        root.mkdir(exist_ok=True,parents=True)
        flip=np.linalg.det(delta)<0
        t[flip]=t[flip][:,[0,2,1,3]]
        meshio.write_points_cells(root/"assembly.vtu",points,[("tetra",t)],point_data={"temperature_C":temp})
        # Recover outward winding from oriented positive-volume tetrahedra.
        oriented=t[:,[[0,2,1],[0,1,3],[0,3,2],[1,2,3]]].reshape(-1,3)
        _,first,count=np.unique(np.sort(oriented,axis=1),axis=0,return_index=True,return_counts=True)
        ids,tri=np.unique(oriented[first[count==1]],return_inverse=True)
        meshio.write_points_cells(root/"surface.vtu",points[ids],[("triangle",tri.reshape(-1,3))],
                                  point_data={"temperature_C":temp[ids]})
        report.render(root/"report.html","CAD body conduction",result,[
            dict(name="Temperature percentiles",x=list(range(101)),xunit="node percentile",yunit="C",
                 lines={"Temperature":np.percentile(temp,np.arange(101))})])
    return result


def active_part(application,expected_part,settings,out,*,result_slot=None):
    """Explicit Python call with an existing late-bound SOLIDWORKS session."""
    part=Path(expected_part).resolve(strict=True)
    if part.suffix.lower()!=".sldprt" or "file" in settings:
        raise ValueError("Specify one native part and thermal settings without a file.")
    doc=application.ActiveDoc
    if doc is None or not part.samefile(doc.GetPathName()):
        raise ValueError("Expected part must be active.")
    if doc.SelectionManager.GetSelectedObjectCount2(-1):
        raise ValueError("Clear selections to export the entire part.")
    if result_slot is None:
        import pythoncom
        from win32com.client import VARIANT
        def result_slot():
            return VARIANT(pythoncom.VT_BYREF | pythoncom.VT_I4,0)
    errors,warnings=result_slot(),result_slot()
    root=Path(out).resolve()
    root.mkdir(parents=True,exist_ok=False)
    path=root/"geometry.step"
    # Current version, silent export. No configuration or selection changes.
    ok=doc.Extension.SaveAs3(str(path),0,1,None,None,errors,warnings)
    if not ok or errors.value or warnings.value or not path.is_file():
        raise ValueError(f"STEP export requires review. Errors {errors.value}, warnings {warnings.value}.")
    return solve(dict(settings,file=str(path)),root)
