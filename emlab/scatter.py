"""Coherent physical-optics plates and thin-wire Galerkin scattering."""
import csv
from pathlib import Path
import numpy as np
from scipy.linalg import eigh
from . import report

C=299792458.
ETA=376.730313668
INC=np.array([1.,0.,0.])
E=np.array([0.,0.,1.])


def _pos(x):
    if type(x) not in (int,float) or not 0<x<1e8:
        raise ValueError("Use a finite positive dimension")
    return x


def _vector(v):
    a=np.asarray(v,float)
    if a.shape!=(3,) or not np.isfinite(a).all():
        raise ValueError("Expected a finite XYZ vector")
    return a


def _plate(panel,k,directions):
    u,v,center=(_vector(panel[key]) for key in ("u_m","v_m","center_m"))
    normal=np.cross(u,v)
    area=np.linalg.norm(normal)
    if not area or abs(u@v)>1e-9*area:
        raise ValueError("Plate edge vectors must be nonzero and perpendicular")
    normal/=area
    if normal@INC>0:
        normal=-normal
    if abs(normal@INC)<1e-8:
        raise ValueError("Grazing illumination is unsupported")
    current=2*np.cross(normal,np.cross(INC,E))/ETA
    q=k*(directions-INC)
    factor=area*np.exp(1j*(q@center))*np.sinc((q@u)/(2*np.pi))*np.sinc((q@v)/(2*np.pi))
    return factor[:,None]*current, min(np.linalg.norm(u),np.linalg.norm(v))


def _wire(spec,k,directions):
    length=_pos(spec["length_m"])
    radius=_pos(spec["radius_m"])
    center=_vector(spec["center_m"])
    n=spec["segments"]
    if type(n)!=int or not 6<=n<=32 or not 2<=length/(n*radius)<=20 or k*length/n>.8 or k*radius>.1:
        raise ValueError("Check thin-wire mesh and radius constraints")
    dz=length/n
    # Piecewise linear current basis with zero current at both tips.
    x,w=np.polynomial.legendre.leggauss(32)
    t=np.tile((x+1)/2,n)
    left=np.repeat(np.arange(n),len(x))
    z=(left+t)*dz-length/2
    weights=np.tile(w*dz/2,n)
    shape=np.eye(n+1)[:,1:n]
    basis=((1-t[:,None])*shape[left]+t[:,None]*shape[left+1])*weights[:,None]
    slope=(shape[left+1]-shape[left])*(weights/dz)[:,None]
    separation=z[:,None]-z
    r=np.hypot(separation,radius)
    # Radius regularizes the reactive kernel. Keep the line radiation kernel
    # for consistency with the far-field power integral.
    kernel=(np.cos(k*r)/r-1j*k*np.sinc(k*separation/np.pi))/(4*np.pi)
    Z=1j*ETA*(k*(basis.T@kernel@basis)-(slope.T@kernel@slope)/k)
    Z=(Z+Z.T)/2
    drive=np.exp(-1j*k*center[0])*basis.sum(axis=0)

    # Truncate poorly radiating subspace only in the modal diagnostics.
    rho,U=eigh(Z.real)
    keep=rho>rho[-1]*1e-8
    transform=U[:,keep]/np.sqrt(rho[keep])
    eig,B=eigh(transform.T@Z.imag@transform)
    modes=transform@B
    amplitudes=(modes.T@drive)/(1+1j*eig)
    modal=[]
    for idx in np.argsort(abs(eig)):
        value=amplitudes[idx]
        modal.append(dict(eigenvalue=float(eig[idx]),significance=float(1/np.hypot(1,eig[idx])),
                          weight_real=float(value.real),weight_imag=float(value.imag),
                          current_shape=modes[:,idx].tolist()))
    solution=np.linalg.solve(Z,drive)
    phase=np.exp(1j*k*(directions@center))
    height=dz*np.arange(1,n)-length/2
    kz=k*directions[:,2]
    spectrum=np.exp(1j*np.outer(kz,height))@solution
    integral=phase*dz*np.sinc(kz*dz/(2*np.pi))**2*spectrum
    info=dict(modes=modal,position_m=height.tolist(),current_real_A=solution.real.tolist(),
              current_imag_A=solution.imag.tolist(),radiated_W=float(.5*np.vdot(solution,Z.real@solution).real),
              extracted_W=float(.5*np.vdot(solution,drive).real),
              modal_relative_error=float(np.linalg.norm(modes@amplitudes-solution)/max(1e-30,np.linalg.norm(solution))))
    return integral[:,None]*E,info


def solve(spec,out=None):
    frequency=spec["frequency_hz"]
    if type(frequency) not in (float,int) or not 1<=frequency<=1e12:
        raise ValueError("Use 1 Hz to 1 THz")
    k=2*np.pi*frequency/C
    angles=np.asarray(spec["azimuth_deg"],float)
    if (angles.ndim!=1 or not 2<=len(angles)<=4096 or not np.isfinite(angles).all()
            or np.any(np.diff(angles)<=0)):
        raise ValueError("Use 2 to 4096 increasing finite azimuths")
    phi=np.deg2rad(angles)
    directions=np.column_stack((np.cos(phi),np.sin(phi),np.zeros_like(phi)))
    panels=spec.get("plates",[])
    if len(panels)>128 or (not panels and "wire" not in spec):
        raise ValueError("Supply at least one scatterer and at most 128 plates")
    total=np.zeros(directions.shape,complex)
    warnings=["Independent PEC scatterers under common illumination. No shadowing, multiple scattering, edge diffraction or feed interaction."]
    minimum=np.inf
    for item in panels:
        moment,side=_plate(item,k,directions)
        total+=moment
        minimum=min(minimum,side)
    if minimum<3*C/frequency:
        warnings.append("Plate edge shorter than three wavelengths. Physical optics may be inaccurate.")
    info={}
    if "wire" in spec:
        moment,info=_wire(spec["wire"],k,directions)
        total+=moment
        warnings.append("Reduced thin-wire kernel. Modal diagnostics truncate weak radiation directions. Check segment refinement.")
    total-=directions*np.sum(total*directions,axis=1)[:,None]
    amplitude=-1j*k*ETA/(4*np.pi)*total
    rcs=4*np.pi*np.sum(abs(amplitude)**2,axis=1)
    peak=float(max(rcs))
    result=dict(headline=f"{peak:.4g} m2 peak sampled RCS",peak_rcs_m2=peak,
                peak_deg=float(angles[np.argmax(rcs)]),rcs_m2=rcs.tolist(),
                wire=info,assumptions=spec,warnings=warnings)
    if out:
        out=Path(out)
        out.mkdir(parents=True,exist_ok=True)
        with (out/"sweep.csv").open("w",newline="",encoding="utf8") as stream:
            writer=csv.writer(stream)
            writer.writerow(["azimuth_deg","rcs_m2","copolar_real_m","copolar_imag_m"])
            writer.writerows(zip(angles,rcs,amplitude[:,2].real,amplitude[:,2].imag))
        charts=[dict(name="Bistatic cross section",x=angles,xunit="deg",yunit="m2",lines={"Total":rcs})]
        if info:
            charts.append(dict(name="Axial current",x=info["position_m"],xunit="m",yunit="A",
                               lines={"Real":info["current_real_A"],"Imaginary":info["current_imag_A"]}))
        report.render(out/"report.html","Plate and wire scattering",result,charts)
    return result
