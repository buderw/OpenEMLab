"""Screen package paths with a local wire-over-plane ladder."""
import copy
from pathlib import Path
import re
import numpy as np
from . import circuit, report
from .board import _positive

MU=4e-7*np.pi
EPS=1/(MU*299792458**2)


def _extract(item,er,sigma):
    radius=_positive(item["diameter_mm"],"diameter")*.0005
    rho=_positive(item["rho_ohm_m"],"resistivity")
    kind=item["kind"]
    if kind=="ball":
        center=np.array(item["center_mm"],float)*.001
        height=_positive(item["height_mm"],"ball height")*.001
        if center.shape!=(3,) or height>=2*radius:
            raise ValueError("Ball height must be smaller than diameter")
        path=center+np.array([[0,0,-height/2],[0,0,height/2]])
    elif kind in ("wire","lead","bump"):
        path=np.array(item["points_mm"],float)*.001
    else:
        raise ValueError("Unsupported package element")
    if (path.ndim!=2 or path.shape[1]!=3 or not 2<=len(path)<=65 or
            not np.isfinite(path).all() or min(path[:,2])<=radius):
        raise ValueError("Keep every path point above the ground plane by more than one radius")
    length=np.linalg.norm(np.diff(path,axis=0),axis=1)
    if min(length)<=0:
        raise ValueError("Zero length element")
    # Integrate local quasi-TEM coefficients along the polyline.
    x,w=np.polynomial.legendre.leggauss(12)
    z=path[:-1,2,None]+(x+1)*np.diff(path[:,2,None],axis=0)/2
    a=np.arccosh(z/radius)
    dl=length[:,None]*w/2
    factor=float((dl*(2*np.pi/a)).sum())
    resistance=rho*length.sum()/(np.pi*radius**2)
    if kind=="ball":
        # Integrate rho dz / (pi*(radius^2-z^2)) between flat cuts.
        resistance=2*rho*np.arctanh(height/(2*radius))/(np.pi*radius)
    return dict(length_mm=float(length.sum()*1000),R_ohm=float(resistance),
                L_H=float((dl*a).sum()*MU/(2*np.pi)),C_F=factor*EPS*er,G_S=factor*sigma)


def solve(spec,out=None):
    er=_positive(spec["er"],"permittivity")
    sigma=spec.get("conductivity_S_m",0.)
    if er<1 or type(sigma) not in (int,float) or not 0<=sigma<np.inf:
        raise ValueError("Invalid dielectric")
    items=copy.deepcopy(spec["links"])
    if not 1<=len(items)<=16:
        raise ValueError("Use one to sixteen named paths")
    for name,changes in spec.get("edits",{}).items():
        if name not in items or set(changes)-set(items[name]) or {"kind","nodes"}&set(changes):
            raise ValueError("Unknown path or geometry edit")
        items[name].update(changes)
    devices=list(spec["devices"])
    _,nodes,_,_=circuit._read(dict(devices=devices))
    if any(n.startswith("pkginternal") for n in nodes):
        raise ValueError("Reserved internal node")
    extracted={}
    for i,(name,item) in enumerate(items.items()):
        a,b=item["nodes"]
        if a==b or any(n not in nodes or not re.fullmatch("[a-z0-9_]+",n) for n in (a,b)):
            raise ValueError("Choose two distinct existing non-ground nodes in the split schematic")
        data=extracted[name]=_extract(item,er,sigma)
        middle=f"pkginternal{i}"
        devices.extend([f"Rpkg{i} {a} {middle} {data['R_ohm']:.16g}",
                        f"Lpkg{i} {middle} {b} {data['L_H']:.16g}"])
        for end,n in enumerate((a,b)):
            devices.append(f"Cpkg{i}_{end} {n} 0 {data['C_F']/2:.16g}")
            if sigma:
                devices.append(f"Rleak{i}_{end} {n} 0 {2/data['G_S']:.16g}")
    cfg=dict(devices=devices,probe=spec["probe"],ac=spec["ac"])
    response=circuit.solve(cfg)
    warnings=["Uncoupled local wire-over-plane approximation with constant DC resistance. "
              "Vertical segments, ball reactances and bends are heuristic. No mutual fields or skin effect."]
    if sum(row["length_mm"] for row in extracted.values())*.001*spec["ac"]["stop_hz"]*np.sqrt(er)>299792458/20:
        warnings.append("Total path exceeds one twentieth wavelength. Use distributed extraction.")
    result=dict(headline=f"{response['peak_ac_V']:.4g} V peak AC output",links=extracted,
                peak_ac_V=response["peak_ac_V"],dc_output_V=response["dc_output_V"],
                warnings=warnings+response["warnings"],assumptions=spec,annotated_devices=devices)
    if out:
        root=Path(out)
        root.mkdir(exist_ok=True,parents=True)
        # Preserve the ordinary circuit deck and AC CSV for independent replay.
        from tempfile import TemporaryDirectory
        with TemporaryDirectory() as temp:
            circuit.solve(cfg,temp)
            for source,target in [("circuit.cir","model.cir"),("sweep.csv","sweep.csv")]:
                (root/target).write_bytes((Path(temp)/source).read_bytes())
        rows=np.genfromtxt(root/"sweep.csv",delimiter=",",names=True)
        report.render(root/"report.html","Package path extraction",result,[
            dict(name="Annotated circuit",x=rows["frequency_Hz"],xunit="Hz",xlog=True,yunit="V",
                 lines={"Output":rows["magnitude_V"]})])
    return result
