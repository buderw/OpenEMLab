"""Steady Cartesian creeping flow and conjugate finite-volume heat transport."""
import numpy as np
from scipy.sparse import lil_matrix, bmat, diags
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import splu
from .dc import _positive
from . import report


def _step(p,d,s=1):
    return tuple(x+(s if j==d else 0) for j,x in enumerate(p))


def _flow(fluid,h,mu):
    """Staggered face velocities, cell pressures, open x ends at unit pressure drop."""
    cells={p:i for i,p in enumerate(map(tuple,np.argwhere(fluid)))}
    nx=fluid.shape[0]
    faces={}
    for p in cells:
        if p[0]==0:
            faces[0,p]=len(faces)
        for d in range(3):
            q=_step(p,d)
            if q in cells or q[0]==nx:
                faces[d,q]=len(faces)
    n=len(faces)
    a=lil_matrix((n,n))
    div=lil_matrix((len(cells),n))
    rhs=np.zeros(n)
    for (d,p),i in faces.items():
        left=_step(p,d,-1)
        if left in cells:
            div[cells[left],i]=1
        else:
            rhs[i]=1
        if p in cells:
            div[cells[p],i]=-1
        # Pressure faces own a half control volume at the open ends.
        for axis in range(3):
            weight=.5 if d==0 and p[0] in (0,nx) and axis!=0 else 1.
            for s in (-1,1):
                q=_step(p,axis,s)
                if (d,q) in faces:
                    a[i,i]+=weight
                    a[i,faces[d,q]]-=weight
                elif axis==0 and (q[0]<0 or q[0]>=nx+int(d==0)):
                    continue
                else:
                    a[i,i]+=weight*(1 if axis==d else 2)
    div=div.tocsr()
    if not cells or connected_components(div@div.T,directed=False)[0]!=1 or not rhs.any() or not fluid[-1].any():
        raise ValueError("Require one connected air volume open at both x ends")
    system=bmat([[a.tocsc(),-div.T],[div,None]],format="csc")
    x=splu(system).solve(np.r_[rhs,np.zeros(len(cells))])
    velocity=x[:n]*h/mu
    return cells,faces,velocity,x[n:],float(np.max(abs(div@velocity)))


def solve(spec,out=None):
    dims=tuple(spec["cells"])
    if len(dims)!=3 or any(type(x)!=int or not 2<=x<=128 for x in dims) or np.prod(dims)>3200:
        raise ValueError("Use 2..128 cells on each axis and <=3200 voxels")
    h=_positive(spec["pitch_mm"],"pitch")*.001
    head=_positive(spec["pressure_Pa"],"pressure")
    rho=_positive(spec.get("rho_kg_m3",1.2),"density")
    cp=_positive(spec.get("cp_J_kgK",1005),"heat capacity")
    mu=_positive(spec.get("mu_Pa_s",1.82e-5),"viscosity")
    inlet=float(spec["inlet_C"])
    resistance=float(spec.get("duct_Pa_s_m3",0))
    if not np.isfinite([inlet,resistance]).all() or resistance<0:
        raise ValueError("Check ambient and duct resistance")
    k=np.full(dims,_positive(spec.get("air_k_W_mK",.026),"air conductivity"))
    fluid=np.ones(dims,bool)
    watts=np.zeros(dims)
    blocks={}
    for item in spec["solids"]:
        lo,hi=item["bounds"]
        name=item["name"]
        if (name in blocks or len(lo)!=3 or len(hi)!=3 or
            any(type(a)!=int or type(b)!=int or not 0<=a<b<=n for a,b,n in zip(lo,hi,dims))):
            raise ValueError("Unique solids with half-open voxel bounds required")
        box=tuple(slice(a,b) for a,b in zip(lo,hi))
        power=float(item.get("W",0))
        if not fluid[box].all() or not np.isfinite(power) or power<0:
            raise ValueError("Overlapping solids or invalid power")
        blocks[name]=box
        fluid[box]=False
        k[box]=_positive(item["k_W_mK"],"solid conductivity")
        watts[box]=power/float(watts[box].size)
    cells,faces,u,p,residual=_flow(fluid,h,mu)
    conductance=sum(u[i]*h*h for (d,q),i in faces.items() if d==0 and q[0]==0)
    pressure=head/(1+resistance*conductance)
    u*=pressure
    p*=pressure
    volume=conductance*pressure
    if not np.isfinite(volume) or volume<=0:
        raise ValueError("No flow through enclosure")
    n=k.size
    ids=np.arange(n).reshape(dims)
    matrix=lil_matrix((n,n))
    for q in np.ndindex(dims):
        i=ids[q]
        for d in range(3):
            r=_step(q,d)
            if r[d]<dims[d]:
                j=ids[r]
                g=2*h/(1/k[q]+1/k[r])
                matrix[i,i]+=g
                matrix[j,j]+=g
                matrix[i,j]-=g
                matrix[j,i]-=g
    speed=np.zeros((*dims,3))
    pressures=np.zeros(dims)
    exhaust=np.zeros(n)
    for q,i in cells.items():
        pressures[q]=p[i]
    for (d,q),i in faces.items():
        left=_step(q,d,-1)
        for loc in (left,q):
            if loc in cells:
                speed[loc][d]+=u[i]/2
        src,dst=(left,q) if u[i]>=0 else (q,left)
        # Temperatures relative to ambient. All incident fluid enters at zero rise.
        if src in cells:
            flux=rho*cp*h*h*abs(u[i])
            j=ids[src]
            matrix[j,j]+=flux
            if dst in cells:
                matrix[ids[dst],j]-=flux
            else:
                exhaust[j]+=flux
    rise=splu(matrix.tocsc()).solve(watts.ravel())
    temp=rise.reshape(dims)+inlet
    peak=float(temp.max())
    re=float(rho*abs(u).max()*h*min(dims[1:])/mu)
    warnings=["Steady incompressible Stokes flow, no slip on solid walls, insulated exterior and first-order upwind heat transport."]
    if re>1:
        warnings.append("Estimated Reynolds number exceeds one. Momentum advection is omitted, check inertial effects.")
    result=dict(headline=f"{peak:.2f} C peak, Re {re:.2g}",peak_C=peak,flow_m3_s=float(volume),
                enclosure_Pa=float(pressure),duct_Pa=float(resistance*volume),
                max_divergence_s=float(residual*pressure/h),Re=re,
                heat_error_W=float(watts.sum()-exhaust@rise),
                outlet_C=float(inlet+exhaust@rise/exhaust.sum()),
                solids={key:dict(peak_C=float(temp[b].max()),mean_C=float(temp[b].mean())) for key,b in blocks.items()},
                warnings=warnings)
    evolution=[]
    if "transient" in spec:
        cfg=spec["transient"]
        capacity=np.full(dims,rho*cp*h**3)
        for item in spec["solids"]:
            capacity[blocks[item["name"]]]=h**3*_positive(item["capacity_J_m3K"],"volumetric heat capacity")
        capacity=capacity.ravel()
        dt=_positive(cfg["dt_s"],"step")
        stages=cfg["stages"]
        if (not stages or any(type(stage["steps"])!=int or stage["steps"]<1 for stage in stages)
                or sum(stage["steps"] for stage in stages)>5000):
            raise ValueError("Use 1..5000 positive time steps")
        factor=splu((matrix.tocsc()+diags(capacity/dt)).tocsc())
        state=np.zeros(n)
        injected=rejected=0.
        evolution.append(dict(time_s=0.,peak_C=inlet,outlet_C=inlet,solid_C=dict.fromkeys(blocks,inlet)))
        for stage in stages:
            source=watts.copy()
            for name,w in stage["power_W"].items():
                if name not in blocks or not np.isfinite(w) or w<0:
                    raise ValueError("Expected known component and nonnegative power")
                source[blocks[name]]=w/source[blocks[name]].size
            for _ in range(stage["steps"]):
                state=factor.solve(source.ravel()+capacity/dt*state)
                injected+=dt*source.sum()
                rejected+=dt*(exhaust@state)
                evolution.append(dict(time_s=dt*len(evolution),peak_C=float(inlet+state.max()),
                                      outlet_C=float(inlet+exhaust@state/exhaust.sum()),
                                      solid_C={k:float(inlet+state.reshape(dims)[b].max()) for k,b in blocks.items()}))
        result.update(transient=evolution,thermal_input_J=float(injected),outflow_J=float(rejected),
                      stored_J=float(capacity@state),energy_error_J=float(injected-rejected-capacity@state))
        result["warnings"].append("Thermal transients start at inlet temperature with fixed flow. Steady fields use base powers.")
    if out:
        import meshio
        vertices=np.indices(tuple(v+1 for v in dims)).reshape(3,-1).T
        corners=np.array([[0,0,0],[1,0,0],[1,1,0],[0,1,0],[0,0,1],[1,0,1],[1,1,1],[0,1,1]])
        coords=np.indices(dims).reshape(3,-1).T[:,None,:]+corners
        hexes=np.ravel_multi_index(coords.transpose(2,0,1),tuple(v+1 for v in dims))
        meshio.write_points_cells(out/"flow.vtu",vertices*h,[("hexahedron",hexes)],
            cell_data={"velocity_m_s":[speed.reshape(-1,3)],"fluid":[fluid.ravel().astype(int)],
                       "pressure_Pa":[pressures.ravel()],"temperature_C":[temp.ravel()]})
        charts=[]
        if evolution:
            charts.append(dict(name="Component peak temperatures",x=[row["time_s"] for row in evolution],
                               xunit="s",yunit="C",lines={name:[row["solid_C"][name] for row in evolution] for name in blocks}))
        for name,unit,field in [("Peak temperature","C",temp),("Peak speed","m/s",np.linalg.norm(speed,axis=3))]:
            charts.append(dict(name=name,x=(np.arange(dims[0])+.5)*h*1000,xunit="mm",yunit=unit,
                               lines={name:field.max(axis=(1,2))}))
        report.render(out/"report.html","3D duct and component cooling",result,charts)
    return result
