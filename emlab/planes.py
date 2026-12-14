"""Parallel-plate, quasi-TEM cavity on the common area of two adjacent pours."""
from pathlib import Path
import csv
import numpy as np
import shapely as sh
from scipy.sparse import coo_matrix, diags, csc_matrix
from scipy.sparse.linalg import splu
from scipy.linalg import eigh
from .board import Board,_positive
from .solid import _planar
from .routes import _dielectric
from .materials import _number
from . import report

MU=4e-7*np.pi
EPS=1/(MU*299792458.**2)


def geometry(spec):
    board=Board(spec)
    p,g=spec["power"],spec["return"]
    if p["net"]==g["net"] or abs(board.layers.index(p["layer"])-board.layers.index(g["layer"]))!=1:
        raise ValueError("Select distinct nets on adjacent layers.")
    board.build({p["net"],g["net"]})
    if board.barrels or board.inventory()["unmodeled"]:
        raise ValueError("Use a plane-only coupon without vias or unsupported copper.")
    top,bottom=(board.copper[(x["net"],x["layer"])] for x in (p,g))
    shape=top.intersection(bottom)
    if shape.is_empty or shape.geom_type!="Polygon":
        raise ValueError("Need a single connected overlap between the planes.")
    plies=_dielectric(board,p["layer"],g["layer"],{})
    if any(t["dielectric_model"]!="constant" for t in plies):
        raise ValueError("Use frequency-independent dielectric parameters.")
    depth=sum(t["thickness_mm"] for t in plies)*.001
    dielectric=depth/sum(t["thickness_mm"]*.001/(t["er"]*(1-1j*t["tan_delta"])) for t in plies)
    resistance=_number(spec,"rho_ohm_m",1.724e-8)*sum(1000/_positive(board.thickness[x["layer"]],"foil") for x in (p,g))
    xy,tri,_=_planar([(None,shape)],{},_positive(spec["mesh_mm"],"mesh_mm"))
    if not 5<=len(xy)<=1400:
        raise ValueError("Choose a mesh with 5..1400 plane nodes.")
    return xy,tri,shape,depth,dielectric,resistance,plies


def assemble(xy,tri):
    # Linear triangles, diagonal area lumping for the displacement current.
    p=xy[tri]*1e-3
    mat=np.concatenate((np.ones((*tri.shape,1)),p),axis=2)
    area=abs(np.linalg.det(mat))/2
    grad=np.linalg.inv(mat)[:,1:,:]
    local=np.einsum("tki,tkj,t->tij",grad,grad,area)
    i=np.repeat(tri,3,axis=1).ravel()
    j=np.tile(tri,(1,3)).ravel()
    k=coo_matrix((local.ravel(),(i,j)),shape=(len(xy),)*2).tocsc()
    mass=np.bincount(tri.ravel(),np.repeat(area/3,3))
    return k,mass,grad


def solve(spec,out=None):
    xy,tri,shape,h,er,r,plies=geometry(spec)
    k,area,grad=assemble(xy,tri)
    if not np.isclose(area.sum()*1e6,shape.area,rtol=1e-6):
        raise ValueError("Mesh area mismatch.")
    l=MU*h
    c=EPS*er.real/h*area
    # Bare, lossless Neumann modes, excluding the spatially constant mode.
    values,vectors=eigh(k.toarray()/l,np.diag(c),subset_by_index=(1,min(6,len(c)-1)))
    modes=np.sqrt(np.maximum(values,0))/(2*np.pi)
    attachments=spec.get("shunts",[])
    ports=spec["ports"]
    if not 1<=len(ports)<=8 or len(attachments)>32:
        raise ValueError("Use 1..8 ports and at most 32 shunts.")
    names=[x["name"] for x in ports+attachments]
    if len(set(names))!=len(names) or any(not isinstance(n,str) or not n for n in names):
        raise ValueError("Give ports and shunts unique names.")
    def contact(item):
        point=sh.Point(item["xy_mm"])
        radius=_positive(item["radius_mm"],"radius_mm")
        if not shape.covers(point):
            raise ValueError("Port center outside plane overlap.")
        weight=area*(np.linalg.norm(xy-np.asarray(point.coords[0]),axis=1)<=radius)
        if not weight.any():
            raise ValueError("Contact missed mesh nodes. Reduce mesh_mm.")
        return weight/weight.sum()
    b=np.column_stack([contact(item) for item in ports])
    if np.linalg.matrix_rank(b)<len(ports):
        raise ValueError("Unresolved independent plane ports.")
    blocks=[]
    for item in attachments:
        u=csc_matrix(contact(item)[:,None])
        blocks.append((u@u.T,_positive(item["r_ohm"],"shunt resistance"),
                       _number(item,"l_h",0),_number(item,"c_f",0)))
    start=_positive(spec["start_hz"],"start_hz")
    end=_positive(spec["stop_hz"],"stop_hz")
    points=spec["points"]
    if type(points)!=int or not 2<=points<=1001 or end<=start:
        raise ValueError("Use 2..1001 increasing positive samples.")
    f=np.geomspace(start,end,points)
    drive=np.array([_number(p,"current_A",float(i==0))*np.exp(1j*np.deg2rad(
        _number(p,"phase_deg",0,minimum=-360,maximum=360))) for i,p in enumerate(ports)])
    if not np.any(drive):
        raise ValueError("Provide a nonzero AC current.")
    probe=_positive(spec.get("field_hz",modes[0]),"field_hz")
    sample=int(np.abs(f-probe).argmin())
    zs=[]
    residual=0.
    for index,hz in enumerate(f):
        jw=2j*np.pi*hz
        sheet=r+jw*l
        a=k/sheet+diags(jw*c*(er/er.real))
        for block,rs,ls,cs in blocks:
            a=a+block/(rs+jw*ls+(1/(jw*cs) if cs else 0))
        try:
            v=splu(a.tocsc()).solve(b.astype(complex))
        except RuntimeError as exc:
            raise ValueError("Singular plane. Verify losses and connectivity.") from exc
        residual=max(residual,float(np.linalg.norm(a@v-b)/np.linalg.norm(b)))
        zs.append(b.T@v)
        if index==sample:
            voltage=v@drive
            current=-np.einsum("tij,tj->ti",grad,voltage[tri])/sheet
    z=np.array(zs)
    result=dict(overlap_mm2=shape.area,nodes=len(xy),interplane_pF=float(c.sum()*1e12),
                loop_pH_per_square=l*1e12,bare_modes_Hz=modes.tolist(),residual=residual,
                first_mode_MHz=float(modes[0]/1e6),field_Hz=float(f[sample]),
                peak_drive_ohm=float(abs(z[:,0,0]).max()),port_order=names[:len(ports)],plies=plies,
                peak_sheet_A_m=float(np.linalg.norm(current,axis=1).max()),
                warnings=["Parallel-plate approximation with open edges, constant DC sheet resistance and uniform contact injection. No fringe fields, vias, skin effect or radiation. Modes exclude shunts and loss."])
    if out is not None:
        import meshio
        out=Path(out)
        data={f"mode_{i+1}":col/np.max(abs(col)) for i,col in enumerate(vectors.T)}
        data.update(V_real=voltage.real,V_imag=voltage.imag,V_abs=abs(voltage))
        j=np.column_stack((current,np.zeros(len(tri))))
        meshio.write_points_cells(out/"plane.vtu",np.column_stack((xy,np.zeros(len(xy)))),[("triangle",tri)],
            point_data=data,cell_data={"J_real_A_m":[j.real],"J_imag_A_m":[j.imag]})
        columns={"frequency_Hz":f}
        charts=[]
        for i,p in enumerate(ports):
            lines={}
            for m,q in enumerate(ports):
                for suffix,component in [("real",z[:,m,i].real),("imag",z[:,m,i].imag)]:
                    columns[f"Z{m+1}{i+1}_{suffix}_ohm"]=component
                lines[q["name"]]=abs(z[:,m,i])
            charts.append(dict(name="Drive at "+p["name"],x=f,xunit="Hz",xlog=True,yunit="ohm",lines=lines))
        with (out/"sweep.csv").open("w",newline="") as stream:
            writer=csv.writer(stream)
            writer.writerow(columns)
            writer.writerows(zip(*columns.values()))
        path=out/"report.html"
        report.render(path,"Plane impedance and cavity modes",result,charts)
        x,y,w,d=shape.bounds
        plots=""
        for label,field in [("AC voltage magnitude (V)",abs(voltage)),("First bare mode",data["mode_1"])]:
            values=field[tri].mean(axis=1)
            scale=(values-values.min())/max(np.ptp(values),1e-30)
            patches="".join(f'<polygon fill="hsl({220-210*t:.1f},75%,48%)" points="'+
                ' '.join(f'{u:.6g},{v:.6g}' for u,v in pts)+f'"><title>{value:.5g}</title></polygon>'
                for t,pts,value in zip(scale,xy[tri],values))
            plots+=f'<section><h3>{label}</h3>Blue {values.min():.4g} to red {values.max():.4g}<svg style="width:100%;max-height:420px" viewBox="{x} {y} {w-x} {d-y}">{patches}</svg></section>'
        path.write_text(path.read_text(encoding="utf8").replace("<main></main>",plots+"<main></main>"),encoding="utf8")
    return result
