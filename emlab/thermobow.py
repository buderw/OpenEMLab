"""One-way airflow, vertical die heat conduction and laminated strip bending."""
from pathlib import Path
import numpy as np
from . import airflow, report
from .dc import _positive


def _mechanics(spec, field):
    thermal = spec["airflow"]
    nx,ny = thermal["cells"]
    dx,dy = thermal["pitch_mm"]
    layers = spec["layers"]
    if not 1<=len(layers)<=24:
        raise ValueError("Use one board layer and up to 23 overlying layers")
    reference = float(spec["stress_free_C"])
    if not np.isfinite(reference):
        raise ValueError("Expected finite stress-free temperature")
    # Axial strain e + z*k. Lengths in mm, stresses in MPa.
    z = np.zeros((ny,nx))
    temp = np.asarray(field,float)
    if temp.shape!=z.shape or not np.isfinite(temp).all():
        raise ValueError("Temperature grid must match airflow cells")
    a = np.zeros((nx,2,2))
    b = np.zeros((nx,2))
    sources = {h["name"]:h for h in thermal["heaters"]}
    applied = set()
    masks = {}
    for i,layer in enumerate(layers):
        name = layer["name"]
        if not name or name in masks:
            raise ValueError("Expected distinct layer names")
        x0,y0,x1,y1 = layer.get("bounds",[0,0,nx,ny])
        if (any(type(k)!=int for k in (x0,y0,x1,y1)) or not 0<=x0<x1<=nx or not 0<=y0<y1<=ny):
            raise ValueError("Use nonempty half-open layer bounds within the thermal grid")
        mask = np.zeros((ny,nx),bool)
        mask[y0:y1,x0:x1] = True
        if not i and (not mask.all() or "mm" in layer):
            raise ValueError("Base layer must cover all cells and inherit thickness from airflow")
        masks[name] = mask

    # A heater assigned to the top face conducts down through that layer and all layers below.
    through = np.zeros_like(z)
    powers = {}
    for layer in reversed(layers):
        name = layer["name"]
        for key in layer.get("heaters",[]):
            if key in applied or key not in sources:
                raise ValueError("Assign every heater exactly once")
            h = sources[key]
            x,y = h["cell"]
            if not masks[name][y,x]:
                raise ValueError("Heater outside layer footprint")
            applied.add(key)
            through[y,x] += h["W"]
        powers[name] = through.copy()
    if applied!=set(sources):
        raise ValueError("Assign every heater exactly once")
    stack = {}
    for i,layer in enumerate(layers):
        name = layer["name"]
        mask = masks[name]
        E = _positive(layer["E_GPa"],"modulus")*1000
        alpha = float(layer["cte_ppm_K"])*1e-6
        if not np.isfinite(alpha):
            raise ValueError("Invalid CTE")
        h = _positive(layer["mm"] if i else thermal["thickness_mm"],"layer thickness")
        slope = (1000*powers[name]/(dx*dy*_positive(layer["k_W_mK"],"conductivity"))
                 if i else np.zeros_like(temp))
        # Temperature slope in K/mm. Exact first and second moments of a linear z profile.
        center = z+h/2
        mean_free = alpha*(temp-reference+slope*h/2)
        weight = mask*E*dy*h
        a[:,0,0] += weight.sum(axis=0)
        a[:,0,1] += (weight*center).sum(axis=0)
        a[:,1,0] = a[:,0,1]
        a[:,1,1] += (weight*(center**2+h*h/12)).sum(axis=0)
        b[:,0] += (weight*mean_free).sum(axis=0)
        b[:,1] += (weight*(mean_free*center+alpha*slope*h*h/12)).sum(axis=0)
        stack[name] = (E,alpha,z,h,temp,slope)
        z = z + mask*h
        temp = temp + mask*slope*h
    strain,curvature = np.linalg.solve(a,b[...,None])[...,0].T
    residual = np.einsum("ijk,ik->ij",a,np.column_stack([strain,curvature]))-b
    details = {}
    maxstress = np.zeros_like(temp)
    for name,(E,alpha,lo,h,lower,slope) in stack.items():
        mask = masks[name]
        upper = lower+slope*h
        bottom = E*(strain+lo*curvature-alpha*(lower-reference))
        top = E*(strain+(lo+h)*curvature-alpha*(upper-reference))
        peak = np.where(mask,np.maximum(abs(bottom),abs(top)),0)
        maxstress = np.maximum(maxstress,peak)
        details[name] = dict(peak_abs_MPa=float(peak.max()),peak_C=float(upper[mask].max()),
                             min_MPa=float(min(bottom[mask].min(),top[mask].min())),
                             max_MPa=float(max(bottom[mask].max(),top[mask].max())),
                             heater_C={})
    for layer in layers:
        name = layer["name"]
        _,_,_,h,lower,slope = stack[name]
        for key in layer.get("heaters",[]):
            x,y = sources[key]["cell"]
            details[name]["heater_C"][key] = float(lower[y,x]+h*slope[y,x])

    # Piecewise constant curvature. Remove rigid rotation by subtracting the end chord.
    theta = np.r_[0.,np.cumsum(curvature*dx)]
    w = np.r_[0.,np.cumsum((theta[1:]+theta[:-1])*dx/2)]
    x = np.arange(nx+1)*dx
    chord = w[-1]/x[-1]
    w -= chord*x
    theta -= chord
    # Include any turning points within cells in the reported maximum.
    roots = np.divide(-theta[:-1],curvature,out=np.zeros(nx),where=curvature!=0).clip(0,dx)
    inside = w[:-1]+roots*theta[:-1]+curvature*roots**2/2
    peak = max(abs(w).max(),abs(inside).max())
    return dict(peak_bow_um=float(peak*1000),bow_um=(w*1000).tolist(),x_mm=x.tolist(),
                peak_slope_rad=float(abs(theta).max()),curvature_per_m=(1000*curvature).tolist(),
                base_extension_um=float(strain.sum()*dx*1000),top_C=temp.tolist(),
                peak_abs_MPa=float(maxstress.max()),stress_map_MPa=maxstress.tolist(),
                layers=details,force_error_N=float(abs(residual[:,0]).max()),
                moment_error_N_mm=float(abs(residual[:,1]).max()))


def solve(spec,out=None):
    flow = airflow.solve(spec["airflow"])
    result = _mechanics(spec,flow["plate_C"])
    warnings = flow["warnings"]+[
        "One-way coupling. Layers conduct heat vertically into an isothermal-through-thickness substrate.",
        "Strip model with common curvature across the width, free expansion and no interfacial shear or twist."]
    if result["peak_slope_rad"]>.1:
        warnings.append("Large slope. Check geometric nonlinearities.")
    result.update(headline=f'{result["peak_bow_um"]:.2f} um maximum bow',
                  cooling=flow,warnings=warnings,assumptions=spec)
    if out:
        x = np.array(result["x_mm"])
        mid = (x[1:]+x[:-1])/2
        charts = [dict(name="Bow relative to chord",x=x,xunit="mm",yunit="um",
                       lines={"Bow":result["bow_um"]})]
        for name,unit,values in [("Substrate","C",flow["plate_C"]),("Upper surface","C",result["top_C"]),
                                 ("Peak absolute axial stress","MPa",result["stress_map_MPa"])]:
            charts.append(dict(name=name,x=mid,xunit="mm",yunit=unit,
                               lines={f"Row {i}":row for i,row in enumerate(values)}))
        report.render(Path(out)/"report.html","Cooling and thermal bow",result,charts)
    return result
