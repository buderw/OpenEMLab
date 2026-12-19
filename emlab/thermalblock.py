"""Publish a static thermal influence matrix without disclosing the source mesh."""
import json
from pathlib import Path
import numpy as np
from scipy.sparse.linalg import splu
from . import assembly3d,report
from .materials import _number

FORMAT="OpenEMLab-thermal-block-1"


def reduce_assembly(spec,ports):
    boxes,skipped=assembly3d._boxes(spec)
    if not 1<=len(ports)<=32 or len(set(ports.values()))!=len(ports):
        raise ValueError("Map unique volume sources to 1 to 32 public terminal names.")
    names=list(boxes)
    if not set(ports.values())<=set(names):
        raise ValueError("Unknown solid.")
    if any(row[3] for row in boxes.values()):
        raise ValueError("Use unpowered solids and supply power at public terminals.")
    points,t,ids=assembly3d._mesh(boxes)
    k=np.array([v[2] for v in boxes.values()])
    film=_number(spec,"film_W_m2K",minimum=1e-9)
    matrix,volume,total=assembly3d._thermal(points,t,ids,k,np.zeros(len(k)),film,0.,operator=True)
    # Each column of B injects one watt uniformly in a named volume.
    # The adjoint measurement B.T returns volume-average temperature.
    b=np.zeros((len(points),len(ports)))
    for j,target in enumerate(ports.values()):
        i=names.index(target)
        mask=ids==i
        np.add.at(b[:,j],t[mask].ravel(),np.repeat(volume[mask]/(4*total[i]),4))
    z=b.T@splu(matrix.tocsc()).solve(b)
    return dict(format=FORMAT,ports=list(ports),film_W_m2K=film,R_K_W=z.tolist()),skipped


def solve(spec,out=None):
    if ("assembly" in spec)==("file" in spec):
        raise ValueError("Choose an assembly to reduce or one exported model.")
    skipped=[]
    if "file" in spec:
        data=json.loads(Path(spec["file"]).read_text(encoding="utf8"))
    else:
        data,skipped=reduce_assembly(spec["assembly"],spec["ports"])
    if set(data)!={"format","ports","film_W_m2K","R_K_W"} or data["format"]!=FORMAT:
        raise ValueError("Unsupported model format.")
    _number(data,"film_W_m2K",minimum=1e-9)
    ports=data["ports"]
    if (not isinstance(ports,list) or not 1<=len(ports)<=32 or
            any(not isinstance(p,str) or not p.strip() for p in ports) or len(set(ports))!=len(ports)):
        raise ValueError("Invalid ports.")
    z=np.array(data["R_K_W"],float)
    if (z.shape!=(len(ports),)*2 or not np.isfinite(z).all() or
            not np.allclose(z,z.T,rtol=1e-8,atol=1e-12) or np.linalg.eigvalsh(z).min()<=0):
        raise ValueError("Use a symmetric positive definite thermal matrix.")
    cases=spec["cases"]
    if not 1<=len(cases)<=1024:
        raise ValueError("Use 1 to 1024 power cases.")
    values=[]
    for row in cases:
        if set(row["power_W"])!=set(ports):
            raise ValueError("Specify all terminal powers.")
        ambient=_number(row,"ambient_C",minimum=-273.15)
        power=np.array([_number(row["power_W"],key) for key in ports])
        values.append(ambient+z@power)
    temp=np.array(values)
    warnings=["Fixed film coefficient and assembly. Volume averages exclude localized peak temperatures.",
              "Only thermal_block.json excludes internal geometry. Review public names before sharing."]
    if skipped:
        warnings.append("Footprints omitted from reduction - "+", ".join(skipped))
    result=dict(headline=f"{temp.max():.4g} C highest terminal mean",peak_mean_C=float(temp.max()),
                terminal_C=dict(zip(ports,temp.T.tolist())),model=data,assumptions=spec,warnings=warnings)
    if out:
        root=Path(out)
        root.mkdir(exist_ok=True,parents=True)
        (root/"thermal_block.json").write_text(json.dumps(data,indent=2,allow_nan=False),encoding="utf8")
        report.render(root/"report.html","Thermal component model",result,[
            dict(name="Volume mean temperatures",x=list(range(len(cases))),xunit="case",
                 yunit="C",lines=result["terminal_C"])])
    return result
