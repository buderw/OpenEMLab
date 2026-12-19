"""Two-aperture parallel-plate FEM from KiCad plane artwork."""
from pathlib import Path
import csv
import numpy as np
from scipy.sparse import coo_matrix,diags
from . import linear
from . import planes, report
from .board import Board
from .materials import _number


def _ports(xy,tri,axis):
    # Collapse the constant aperture mode at each end to one voltage DOF.
    edges=np.sort(tri[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1)
    edges,count=np.unique(edges,axis=0,return_counts=True)
    outer=edges[count==1]
    u=xy[:,axis]
    labels=np.full(len(u),-1)
    widths=[]
    for i,x in enumerate([u.min(),u.max()]):
        nodes=np.flatnonzero(u==x)
        side=outer[(u[outer]==x).all(axis=1)]
        if (not len(side) or len(side)!=len(nodes)-1 or len(np.unique(side))!=len(nodes)):
            raise ValueError("Use a single straight extreme edge per terminal.")
        widths.append(np.ptp(xy[nodes,1-axis])*.001)
        labels[nodes]=i
    inner=np.count_nonzero(labels<0)
    labels[labels<0]=np.arange(inner)+2
    projection=coo_matrix((np.ones(len(u)),(np.arange(len(u)),labels)),shape=(len(u),inner+2)).tocsc()
    return projection,np.array(widths)


def _excite(drives,ref,h):
    wave=np.zeros(2,complex)
    for source in drives:
        p=source["port"]
        if type(p)!=int or p not in (1,2):
            raise ValueError("Choose port 1 or 2.")
        amp=_number(source,"amplitude")
        phase=_number(source,"phase_deg",0,minimum=-360,maximum=360)
        # RMS incident voltage for a matched Thevenin or Norton generator,
        # or a guided plane wave with a specified gap electric field.
        scale={"voltage_V":.5,"current_A":.5*ref,"plane_wave_V_m":h}.get(source["type"])
        if scale is None:
            raise ValueError("Unknown source.")
        wave[p-1]+=amp*scale*np.exp(1j*np.deg2rad(phase))/np.sqrt(ref)
    return wave


def solve(spec,out=None):
    board=Board(spec)
    xy,tri,_,h,er,r,_=planes.geometry(spec,board)
    ref=_number(spec,"reference_ohm",minimum=1e-6)
    f=np.asarray(spec["frequency_hz"],float)
    if (f.ndim!=1 or not 2<=len(f)<=501 or not np.isfinite(f).all()
            or f[0]<=0 or np.any(np.diff(f)<=0)):
        raise ValueError("Use 2 to 501 increasing positive frequencies.")
    axis=spec.get("axis","x")
    if axis not in ("x","y"):
        raise ValueError("Use x or y.")
    P,widths=_ports(xy,tri,"xy".index(axis))
    k,mass,_=planes.assemble(xy,tri)
    # Consistent area mass for distributed capacitance.
    pts=xy[tri]*.001
    area=abs(np.linalg.det(pts[:,1:]-pts[:,:1]))/2
    local=area[:,None,None]*(np.eye(3)+1)/12
    mass=coo_matrix((local.ravel(),(tri.repeat(3,axis=1).ravel(),np.tile(tri,(1,3)).ravel())),
                    shape=k.shape).tocsc()
    K=P.T@k@P
    C=(P.T@mass@P)*(planes.EPS*er/h)
    zs=planes.sheet_z(spec,board,f,r)
    n=P.shape[1]
    drive=np.eye(n,2,dtype=complex)
    termination=diags(np.r_[1.,1.,np.zeros(n-2)]/ref)
    matrices=[]
    for hz,sheet in zip(f,zs):
        jw=2j*np.pi*hz
        operator=K/(sheet+jw*planes.MU*h)+jw*C+termination
        try:
            volts=linear.solve(operator,drive*2/np.sqrt(ref),spec.get("backend","cpu"))
        except RuntimeError as exc:
            raise ValueError("Singular planar resonance.") from exc
        matrices.append(volts[:2]/np.sqrt(ref)-np.eye(2))
    s=np.asarray(matrices)
    inc=_excite(spec.get("drives",[]),ref,h)
    outgoing=s@inc
    voltage=np.sqrt(ref)*(inc+outgoing)
    accepted=np.sum(abs(inc)**2)-np.sum(abs(outgoing)**2,axis=1)
    loss=-20*np.log10(np.maximum(abs(s[:,1,0]),1e-15))
    sv=float(np.linalg.svd(s,compute_uv=False).max())
    warnings=["Vertical electric field only. Ideal uniform voltage at each end and magnetic sidewalls. No edge radiation, vertical modes or vias.",
              "Plane-wave drive specifies a guided incident field at the reference impedance. No free-space illumination."]
    wavelength=299792458/f[-1]/np.sqrt(er.real)
    if spec["mesh_mm"]*.001>wavelength/20:
        warnings.append("Refine the mesh for the shortest wavelength.")
    if widths.max()>wavelength/2:
        warnings.append("Higher transverse aperture modes may propagate. Check port placement.")
    if h>wavelength/10:
        warnings.append("Large gap relative to wavelength. Check the vertical field approximation.")
    if sv>1.000001:
        warnings.append("Observed nonpassive sample. Check resolution.")
    result=dict(headline=f"{loss.max():.4g} dB peak insertion loss",nodes=len(xy),gap_mm=h*1000,
                aperture_mm=(widths*1000).tolist(),peak_loss_dB=float(loss.max()),max_singular_value=sv,
                peak_accepted_W=float(accepted.max()),port_peak_rms_V=abs(voltage).max(axis=0).tolist(),
                s_real=s.real.tolist(),s_imag=s.imag.tolist(),warnings=warnings,assumptions=spec)
    if out:
        out=Path(out)
        out.mkdir(exist_ok=True,parents=True)
        with (out/"channel.s2p").open("w",encoding="ascii") as stream:
            stream.write(f"# Hz S RI R {ref}\n")
            for hz,row in zip(f,s):
                print(hz,*[a for z in row.T.flat for a in (z.real,z.imag)],file=stream)
        with (out/"sweep.csv").open("w",encoding="utf8",newline="") as stream:
            writer=csv.writer(stream)
            writer.writerow(["frequency_Hz","loss_dB","V1_real","V1_imag","V2_real","V2_imag","accepted_W"])
            for hz,il,(a,b),power in zip(f,loss,voltage,accepted):
                writer.writerow([hz,il,a.real,a.imag,b.real,b.imag,power])
        report.render(out/"report.html","Parallel-plate wave extraction",result,[
            dict(name="Scattering",x=f,xunit="Hz",yunit="dB",lines={"S21":-loss,
                 "S11":20*np.log10(np.maximum(abs(s[:,0,0]),1e-15))}),
            dict(name="Driven terminal voltage",x=f,xunit="Hz",yunit="V RMS",
                 lines={"Near":abs(voltage[:,0]),"Far":abs(voltage[:,1])})])
    return result
