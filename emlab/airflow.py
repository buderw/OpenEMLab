"""Shallow-gap pressure flow coupled to plate conduction and air enthalpy."""
import numpy as np
from scipy.sparse import coo_matrix, diags, bmat
from scipy.sparse.linalg import spsolve
from . import report
from .dc import _positive


def solve(spec, out=None):
    nx, ny = spec["cells"]
    n = nx*ny
    if any(type(x)!=int or x<1 for x in (nx,ny)) or n>16000:
        raise ValueError("Use 1..16000 cells")
    dx,dy = [_positive(x,"pitch")*.001 for x in spec["pitch_mm"]]
    gap = np.full(n,_positive(spec["gap_mm"],"gap")*.001)
    def idx(cell):
        x,y = cell
        if type(x)!=int or type(y)!=int or not (0<=x<nx and 0<=y<ny):
            raise ValueError("Cell outside enclosure")
        return y*nx+x
    for item in spec.get("restrictions",[]):
        gap[idx(item["cell"])] = _positive(item["gap_mm"],"gap")*.001
    k = _positive(spec["k_W_mK"],"conductivity")*_positive(spec["thickness_mm"],"thickness")*.001
    film = _positive(spec["h_W_m2K"],"film")*dx*dy
    cp = _positive(spec.get("cp_J_kgK",1005),"heat capacity")
    rho = _positive(spec.get("rho_kg_m3",1.2),"density")
    mu = _positive(spec.get("mu_Pa_s",1.82e-5),"viscosity")
    inlet = float(spec["inlet_C"])
    head = float(spec.get("pressure_Pa",0))
    vertical = spec.get("vertical",False)
    if (type(vertical)!=bool or not np.isfinite([head,inlet]).all() or inlet<=-273.15
            or head<0 or (not head and not vertical)):
        raise ValueError("Specify positive pressure or a vertical heated gap")
    heaters = {}
    power = np.zeros(n)
    for item in spec["heaters"]:
        name = item["name"]
        if name in heaters:
            raise ValueError("Duplicate source")
        heaters[name] = i = idx(item["cell"])
        power[i] += _positive(item["W"],"heater")
    if not heaters:
        raise ValueError("Heat sources required")
    # Directed faces. -1 represents an ambient reservoir at either opening.
    faces = []
    for i in range(n):
        y,x = divmod(i,nx)
        if not x:
            faces.append((-1,i,dx/2,dy,1))
        faces.append((i,i+1,dx,dy,1) if x+1<nx else (i,-1,dx/2,dy,1))
        if y+1<ny:
            faces.append((i,i+nx,dy,dx,0))
    a,b,d,w,axial = np.asarray(faces).T
    a,b = a.astype(int),b.astype(int)
    internal = (a>=0)&(b>=0)
    edges = np.arange(len(a))
    def incidence(u):
        return coo_matrix((np.ones(sum(u>=0)),(u[u>=0],edges[u>=0])),shape=(n,len(edges))).tocsr()
    left,right = incidence(a),incidence(b)
    D = left-right
    # Series half-cell hydraulic resistances, fully developed laminar slit flow.
    mean = diags(1/(1+internal.astype(float)))@(left+right).T
    conduct = w/(12*mu*d*(mean@(gap**-3)))
    pressure = D@diags(conduct)@D.T
    plate = D@diags(k*w/d*internal)@D.T
    H = diags(np.full(n,film))
    guess = np.full(n,5.)
    residuals = []
    for _ in range(100):
        drive = head*(a<0)
        if vertical:
            drive = drive+rho*9.80665*axial*d*(mean@guess)/(273.15+inlet)
        p = spsolve(pressure.tocsc(),-D@(conduct*drive))
        q = conduct*(D.T@p+drive)
        # Upwind enthalpy flux. Ambient inflows carry zero excess enthalpy.
        transport = rho*cp*D@(diags(np.maximum(q,0))@left.T+diags(np.minimum(q,0))@right.T)
        matrix = bmat([[plate+H,-H],[-H,transport+H]],format="csc")
        temp = spsolve(matrix,np.r_[power,np.zeros(n)])
        solid,air = temp[:n],temp[n:]
        error = float(np.max(abs(guess-air)))
        residuals.append(error)
        if not np.isfinite(temp).all():
            raise ValueError("Singular thermal system")
        if not vertical or error<1e-7:
            break
        guess = .5*(guess+air)
    else:
        raise ValueError("Buoyancy iteration did not converge")
    outlet = np.maximum(q*(b<0),0)+np.maximum(-q*(a<0),0)
    warnings = ["Shallow laminar slit model with prescribed film coefficient and ambient openings."]
    re = 2*rho*abs(q)/(mu*w)
    if re.max()>2000 or gap.max()>min(dx,dy)*.3:
        warnings.append("Check shallow-gap and laminar assumptions before use.")
    if vertical and air.max()>.1*(273.15+inlet):
        warnings.append("Large air temperature rise for linearized buoyancy.")
    result = dict(headline=f"{max(solid)+inlet:.2f} C peak",iterations=len(residuals),
                  mass_flow_g_s=float(1000*rho*outlet.sum()),max_Re=float(re.max()),
                  balance_error_W=float(power.sum()-rho*cp*outlet@(mean@air)),
                  max_mass_residual_kg_s=float(rho*abs(D@q).max()),warnings=warnings,
                  pressure_Pa=p.reshape(ny,nx).tolist(),plate_C=(solid+inlet).reshape(ny,nx).tolist(),
                  air_C=(air+inlet).reshape(ny,nx).tolist(),source_C={k:float(solid[i]+inlet) for k,i in heaters.items()},
                  faces=[dict(start=int(i),end=int(j),flow_g_s=float(1000*rho*f)) for i,j,f in zip(a,b,q)])
    if out:
        report.render(out/"report.html","Enclosure pressure and cooling",result,[
            dict(name=name,x=((np.arange(nx)+.5)*dx*1000).tolist(),xunit="mm",yunit=unit,
                 lines={f"Row {i}":row for i,row in enumerate(result[name])})
            for name,unit in [("pressure_Pa","Pa"),("air_C","C"),("plate_C","C")]])
    return result
