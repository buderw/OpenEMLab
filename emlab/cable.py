"""Electrostatic boundary elements and lossless TEM propagation for round wires."""
from pathlib import Path
import csv
import numpy as np
from . import report

C0=299792458.
MU0=4e-7*np.pi


def _number(v):
    if isinstance(v,bool) or not isinstance(v,(int,float)) or not np.isfinite(v) or v<=0:
        raise ValueError("Expected finite positive value")
    return float(v)


def _section(wires,er,n):
    """Constant charge per circular panel, midpoint collocation, exact plane images."""
    if type(n)!=int or not 8<=n<=96 or len(wires)*n>640:
        raise ValueError("Use 8..96 panels per wire and at most 640 total")
    centers=np.array([[w["x_mm"],w["height_mm"]] for w in wires],float)
    radii=np.array([_number(w["radius_mm"]) for w in wires])
    if not np.isfinite(centers).all() or np.any(centers[:,1]<=radii):
        raise ValueError("Wires must be above the ground plane")
    separation=np.linalg.norm(centers[:,None]-centers,axis=2)
    np.fill_diagonal(separation,np.inf)
    if np.any(separation<=radii[:,None]+radii):
        raise ValueError("Touching or overlapping wires")
    center=np.repeat(centers[:,0]+1j*centers[:,1],n)
    radius=np.repeat(radii,n)
    angle=np.tile(np.arange(n)*2*np.pi/n,len(wires))
    radial=radius*np.exp(1j*angle)
    u,w=np.polynomial.legendre.leggauss(12)
    # Integrate each half panel after t=s^2. Subtract the self logarithm analytically.
    s=(u+1)/2
    h=np.pi/n
    def influence(target,self_term):
        a=np.zeros((len(center),len(center)))
        for x,weight in zip(s,w):
            for sign in (-1,1):
                src=center+radial*np.exp(1j*sign*h*(x*x if self_term else 1-x*x))
                distance=abs(target[:,None]-src)
                if self_term:
                    distance[np.diag_indices(len(center))]=2*radius*np.sin(h*x*x/2)/(x*x)
                a+=(weight*x/2)*np.log(abs(target[:,None]-src.conj())/distance)
        if self_term:
            a[np.diag_indices(len(center))]+=1
        return a
    rhs=np.repeat(np.eye(len(wires)),n,axis=0)
    a=influence(center+radial,True)
    q=np.linalg.solve(a,rhs)
    # Sample away from each panel's collocation point, including boundary discretization error.
    probe=influence(center+radial*np.exp(1j*h),False)
    error=float(np.max(abs(probe@q-rhs)))
    cap=(rhs.T@q)*(2*np.pi*er/(MU0*C0**2))
    asym=float(abs(cap-cap.T).max()/np.diag(cap).max())
    cap=(cap+cap.T)/2
    if not np.isfinite(cap).all() or np.linalg.eigvalsh(cap).min()<=0:
        raise ValueError("Invalid capacitance. Refine cable section.")
    return cap,error,asym


def _scatter(f,delay,zc,reference):
    """Power-wave S for unequal real references. Current direction is into each port."""
    k=len(zc)
    identity=np.eye(k)
    root=np.diag(np.sqrt(reference))
    inv=np.diag(1/np.sqrt(reference))
    y=np.linalg.inv(zc)
    s=[]
    for angle in 2*np.pi*f*delay:
        c=np.cos(angle)*identity
        v=1j*np.sin(angle)
        # [Vnear; Iforward] = transfer [Vfar; -Ifar].
        transfer=np.block([[c,v*zc],[v*y,c]])
        left=np.vstack([root[:k],-inv[:k]])
        right=np.vstack([root[k:],-inv[k:]])
        known_left=np.vstack([root[:k],inv[:k]])
        known_right=np.vstack([root[k:],inv[k:]])
        s.append(np.linalg.solve(left-transfer@known_right,transfer@right-known_left))
    return np.array(s)


def _db(v):
    return 20*np.log10(np.maximum(abs(v),1e-15))


def solve(spec,out=None):
    wires=spec["wires"]
    if not 1<=len(wires)<=16:
        raise ValueError("Use 1..16 wires")
    names=[w["name"] for w in wires]
    ports=[w[key] for key in ("near_pin","far_pin") for w in wires]
    for group in (names,ports):
        if not all(isinstance(v,str) and v.strip() for v in group) or len(group)!=len(set(group)):
            raise ValueError("Use unique wire names and unique connector pins")
    er=_number(spec["er"])
    if er<1:
        raise ValueError("Expected er >= 1")
    cap,error,asym=_section(wires,er,spec.get("panels",32))
    velocity=C0/np.sqrt(er)
    zc=np.linalg.inv(cap)/velocity
    delay=_number(spec["length_m"])/velocity
    ref=np.array([_number(w[key]) for key in ("source_ohm","load_ohm") for w in wires])
    f=np.asarray(spec["frequency_hz"],float)
    if f.ndim!=1 or not 2<=len(f)<=2001 or not np.isfinite(f).all() or f[0]<0 or np.any(np.diff(f)<=0):
        raise ValueError("Choose 2..2001 increasing nonnegative frequencies")
    s=_scatter(f,delay,zc,ref)
    j=names.index(spec["drive"])
    n=len(wires)
    near,far=_db(s[:,:n,j]),_db(s[:,n:,j])
    checks={}
    for i,name in enumerate(names):
        if i!=j:
            checks[name]=dict(peak_NEXT_dB=float(near[:,i].max()),peak_FEXT_dB=float(far[:,i].max()),
                              NEXT_Hz=float(f[near[:,i].argmax()]),FEXT_Hz=float(f[far[:,i].argmax()]))
    worst=max((v["peak_NEXT_dB"] for v in checks.values()),default=None)
    warnings=["Infinite ideal ground, homogeneous lossless medium, straight PEC wires and resistive terminations. "
              "No twist, connector fields, radiation or conductor loss. Refine panel and frequency grids."]
    if error>.005 or asym>.001:
        warnings.append("Large boundary or reciprocity error. Increase panel count or wire clearance.")
    result=dict(headline=f"{worst:.2f} dB peak NEXT" if checks else f"{zc[0,0]:.3f} ohm line",
                delay_ns=float(delay*1e9),wire_order=names,port_order=ports,reference_ohm=ref.tolist(),
                C_pF_m=(cap*1e12).tolist(),L_nH_m=(zc/velocity*1e9).tolist(),Zc_ohm=zc.tolist(),
                boundary_error_V=error,raw_C_asymmetry=asym,drive=spec["drive"],victims=checks,
                power_error=float(abs(s.conj().transpose(0,2,1)@s-np.eye(2*n)).max()),
                reciprocity_error=float(abs(s-s.transpose(0,2,1)).max()),warnings=warnings,
                worst_IL_dB=float(-far[:,j].min()),min_RL_dB=float(-near[:,j].max()))
    if out is not None:
        out=Path(out)
        with (out/"sweep.csv").open("w",newline="") as stream:
            writer=csv.writer(stream)
            writer.writerow(["frequency_Hz"]+[f"S{i+1}_{j+1}_{p}" for i in range(2*n) for p in ("real","imag")])
            for hz,row in zip(f,s[:,:,j]):
                writer.writerow([hz]+[v for z in row for v in (z.real,z.imag)])
        charts=[dict(name="Driven wire",x=f,xunit="Hz",yunit="dB",
                     lines={"Insertion loss":-far[:,j],"Return loss":-near[:,j]})]
        if checks:
            for label,levels in [("Near-end crosstalk",near),("Far-end crosstalk",far)]:
                charts.append(dict(name=label,x=f,xunit="Hz",yunit="dB",
                                   lines={name:levels[:,i] for i,name in enumerate(names) if i!=j}))
        report.render(out/"report.html","Coupled harness wires",result,charts)
    return result
