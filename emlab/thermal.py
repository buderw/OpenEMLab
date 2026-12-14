"""Heat transfer and steady electrical feedback on copper solids. SI units except coordinates and temperatures."""
import csv
from pathlib import Path
import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import splu
from scipy.sparse.csgraph import connected_components
from .solid import _basis, _matrix
from .solid_view import boundary
from .board import _positive


def _operator(points,tets,settings,anchors):
    """Factor the fixed thermal stiffness once per mesh."""
    xyz=np.asarray(points,float)
    cells=np.asarray(tets).copy()
    n=len(xyz)
    k=_positive(settings["conductivity_W_mK"],"copper conductivity")
    ambient=float(settings["ambient_C"])
    h=float(settings.get("effective_h_W_m2K",0))
    if not np.isfinite([ambient,h]).all() or ambient<=-273.15 or h<0:
        raise ValueError("Check ambient temperature and effective film coefficient.")
    grad,vol=_basis(xyz,cells)
    K,_=_matrix(np.arange(n),{},cells,grad,vol,1/k,{})
    def lump(q):
        return np.bincount(cells.ravel(),np.repeat(q/4,4),minlength=n)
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
    steady=splu(base)

    def evaluate(power):
        power=np.asarray(power,float)
        if power.shape!=(len(cells),) or not np.isfinite(power).all() or np.any(power<0):
            raise ValueError("Need nonnegative loss in watts per tetrahedron.")
        heat=lump(power)
        rise=np.zeros(n)
        rise[free]=steady.solve(heat[free])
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
    return evaluate


def conduct(points,tets,power,settings,anchors):
    """Solve with prescribed element power in watts."""
    if "feedback" in settings:
        raise ValueError("Use solid.solve for electrical feedback.")
    return _operator(points,tets,settings,anchors)(power)


class CopperHeat:
    """Steady thermal solve and optional Picard updates on the electrical mesh."""

    def __init__(self, xyz, tets, terminals, rho, settings):
        fixed=settings.get("ambient_terminals",[])
        if not set(fixed)<=set(terminals):
            raise ValueError("Unknown ambient terminal.")
        anchors=np.zeros(len(xyz),bool)
        for key in fixed:
            anchors[terminals[key]]=True
        self.rho_ref=rho
        self.tets=tets
        self.coupled="feedback" in settings
        if self.coupled:
            if "transient" in settings:
                raise ValueError("Feedback supports steady analysis only. Remove transient.")
            opt=settings["feedback"]
            if not isinstance(opt,dict):
                raise ValueError("feedback requires an object with reference_C and alpha_per_K.")
            self.alpha=_positive(opt.get("alpha_per_K"),"alpha_per_K")
            self.reference=opt.get("reference_C")
            if type(self.reference) not in (float,int) or not np.isfinite(self.reference) or self.reference<=-273.15:
                raise ValueError("Supply the resistivity reference_C above absolute zero.")
            self.tol_T=_positive(opt.get("temperature_tolerance_K",.001),"temperature_tolerance_K")
            self.tol_V=_positive(opt.get("voltage_tolerance_V",1e-6),"voltage_tolerance_V")
            self.limit=opt.get("max_iterations",40)
            if type(self.limit)!=int or not 2<=self.limit<=100:
                raise ValueError("Use 2 to 100 feedback iterations.")
            self.steps=[]
            self.previous_v=None
            self.guess=np.full(len(xyz),float(settings["ambient_C"]))
        self.evaluate=_operator(xyz,tets,settings,anchors)

    def resistivity(self):
        if not self.coupled:
            return self.rho_ref
        cell_T=self.guess[self.tets].mean(axis=1)
        rho=self.rho_ref*(1+self.alpha*(cell_T-self.reference))
        if not np.isfinite(rho).all() or (rho<=0).any():
            raise ValueError("Nonphysical resistivity. Check reference temperature and coefficient.")
        return rho

    def converged(self,v,loss):
        self.temperature,self.summary,self.history=self.evaluate(loss)
        if not self.coupled:
            return True
        dt=float(np.max(np.abs(self.temperature-self.guess)))
        dv=None if self.previous_v is None else float(np.max(np.abs(v-self.previous_v)))
        self.steps.append(dict(iteration=len(self.steps)+1,peak_C=self.summary["steady_peak_C"],
                               copper_loss_W=self.summary["copper_heat_W"],
                               temperature_residual_K=dt,voltage_change_V=dv))
        if dv is not None and dt<=self.tol_T and dv<=self.tol_V:
            self.summary["feedback"]=dict(iterations=len(self.steps),trace=self.steps,
                temperature_tolerance_K=self.tol_T,voltage_tolerance_V=self.tol_V,
                max_iterations=self.limit)
            return True
        if len(self.steps)>=self.limit:
            raise ValueError(f"Electrothermal feedback did not converge in {self.limit} iterations "
                             f"(temperature residual {dt:.4g} K, voltage change {dv:.4g} V). "
                             "Check cooling, current, material model and tolerances.")
        self.previous_v=v
        self.guess=self.temperature
        return False

    def report(self,result,out):
        result["thermal"]=self.summary
        result["checks"]["relative_heat_balance"]=self.summary["relative_heat_balance"]
        scope=("Steady copper-only feedback with linear resistivity." if self.coupled else
               "One-way copper-only heat model with fixed electrical loss.")
        result["warnings"].append(scope+" Effective film applies on every exterior copper face including buried surfaces. No laminate, package, contact heating or airflow.")
        if out is not None and self.history:
            with (Path(out)/"thermal.csv").open("w",newline="") as stream:
                writer=csv.writer(stream)
                writer.writerow(["time_s","peak_C","steady_hotspot_C"])
                writer.writerows(self.history)
