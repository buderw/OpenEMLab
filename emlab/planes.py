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


def geometry(spec,board=None):
    board=board or Board(spec)
    p,g=spec["power"],spec["return"]
    routed=spec.get("routed_returns",False)
    if type(routed)!=bool or (routed and p["net"]!=g["net"]):
        raise ValueError("Routed returns require one reference net on two layers.")
    if (not routed and p["net"]==g["net"]) or abs(board.layers.index(p["layer"])-board.layers.index(g["layer"]))!=1:
        raise ValueError("Select distinct nets on adjacent layers.")
    board.build({p["net"],g["net"]})
    if (board.barrels and not routed) or board.inventory()["unmodeled"]:
        raise ValueError("Use a plane-only coupon without vias or unsupported copper.")
    top,bottom=(board.copper[(x["net"],x["layer"])] for x in (p,g))
    shape=top.intersection(bottom)
    if routed:
        shape=shape.simplify(min(.005,float(spec["mesh_mm"])/20),preserve_topology=True)
    if shape.is_empty or shape.geom_type!="Polygon":
        raise ValueError("Need a single connected overlap between the planes.")
    plies=_dielectric(board,p["layer"],g["layer"],{})
    if any(t["dielectric_model"]!="constant" for t in plies):
        raise ValueError("Use frequency-independent dielectric parameters.")
    depth=sum(t["thickness_mm"] for t in plies)*.001
    dielectric=depth/sum(t["thickness_mm"]*.001/(t["er"]*(1-1j*t["tan_delta"])) for t in plies)
    rho=_number(spec,"rho_ohm_m",1.724e-8)
    resistance=sum(1/sum(t/r for t,r in _foil(board,x,rho)) for x in (p,g)) if rho else 0.
    if not rho and any("foil_stack" in x for x in (p,g)):
        raise ValueError("Use positive resistivity for foil stacks")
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


def _foil(board,layer,rho):
    total=_positive(board.thickness[layer["layer"]],"foil")*.001
    if "foil_stack" not in layer:
        return [(total,rho)]
    rows=[(_positive(item["thickness_um"],"foil ply")*1e-6,
           _positive(item["rho_ohm_m"],"foil resistivity")) for item in layer["foil_stack"]]
    if not 1<=len(rows)<=20 or not np.isclose(sum(t for t,_ in rows),total,atol=1e-12,rtol=1e-6):
        raise ValueError("Foil stack must sum to board copper thickness")
    return rows


def sheet_z(spec,board,f,r):
    """Finite-thickness slab with one-sided excitation and optional roughness excess."""
    if not spec.get("skin_effect",False):
        if any("roughness" in spec[key] for key in ("power","return")):
            raise ValueError("Enable skin_effect for plane roughness")
        return np.full_like(f,r,dtype=complex)
    from .materials import roughness
    rho=_positive(spec.get("rho_ohm_m",1.724e-8),"resistivity")
    result=np.zeros_like(f,dtype=complex)
    for key in ("power","return"):
        layer=spec[key]
        # Start at the open back face (zero tangential H) and transform toward the dielectric.
        admittance=np.zeros_like(result)
        for thickness,resistivity in reversed(_foil(board,layer,rho)):
            scale=np.sqrt(np.pi*MU*f*resistivity)
            zc=(1+1j)*scale
            tanh=np.tanh(zc*thickness/resistivity)
            admittance=(admittance+tanh/zc)/(1+zc*admittance*tanh)
        result+=1/admittance
        if "roughness" in layer:
            result+=scale*roughness(layer["roughness"],f,resistivity)
    return result


def mount_geometry(mount,spec):
    if "board" not in mount:
        pair=np.asarray(mount["via_xy_mm"],float)
        if pair.shape!=(2,2) or not np.isfinite(pair).all():
            raise ValueError("Provide two via center coordinates")
        return pair,_positive(mount["outer_diameter_mm"],"via diameter"),_positive(mount["length_mm"],"via length")
    if set(mount)!={"board","vias","plating_mm"} or len(mount["vias"])!=2:
        raise ValueError("Select power and return vias and plating in a mounting layout")
    pcb=Board(dict(board=mount["board"]))
    nets=[spec[k]["net"] for k in ("power","return")]
    pcb.build(set(nets))
    barrels={b.name:b for b in pcb.barrels}
    if any(name not in barrels for name in mount["vias"]):
        raise ValueError("Unknown mounting via")
    a,b=[barrels[name] for name in mount["vias"]]
    if ([a.net,b.net]!=nets or a.layers!=b.layers or a.drill!=b.drill or a.backdrill or b.backdrill
            or not a.pad_diameters_mm or not b.pad_diameters_mm):
        raise ValueError("Use matching round power and return via spans without backdrills")
    depth=pcb.z[a.layers[-1]]-pcb.z[a.layers[0]]
    return np.array([a.center,b.center]),a.drill+2*_positive(mount["plating_mm"],"plating"),depth


def spreading(k,reference):
    """Unit-sheet effective resistance from each point node to a distributed terminal."""
    grounded=k[1:,1:].toarray()
    inv=np.linalg.inv(grounded)
    v=inv@reference[1:]
    return np.maximum(0,np.r_[0.,inv.diagonal()-2*v]+reference[1:]@v)


def solve(spec,out=None,*,return_z=False,grid=None):
    board=Board(spec)
    xy,tri,shape,h,er,r,plies=geometry(spec,board)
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
    if not 1<=len(ports)<=32 or len(attachments)>32:
        raise ValueError("Use 1..32 ports and at most 32 shunts.")
    names=[x["name"] for x in ports+attachments]
    if len(set(names))!=len(names) or any(not isinstance(n,str) or not n for n in names):
        raise ValueError("Give ports and shunts unique names.")
    def contact(item):
        if "pin" in item:
            pin=item["pin"]
            power=spec["power"]
            if "xy_mm" in item or "radius_mm" in item or board.pad_net(pin)!=power["net"]:
                raise ValueError("Select one power pin without a separate contact circle")
            key,pad=board.contacts[pin]
            if key[1]!=power["layer"] or not shape.covers(pad):
                raise ValueError("Pin outside selected power plane overlap")
            weight=area*sh.covers(pad,sh.points(xy))
            if not weight.any():
                raise ValueError("Pin missed mesh nodes. Reduce mesh_mm.")
            return weight/weight.sum()
        point=sh.Point(item["xy_mm"])
        radius=_positive(item["radius_mm"],"radius_mm")
        if not shape.covers(point) and not (spec.get("routed_returns") and shape.distance(point)<radius):
            raise ValueError("Port center outside plane overlap.")
        weight=area*(np.linalg.norm(xy-np.asarray(point.coords[0]),axis=1)<=radius)
        if not weight.any():
            raise ValueError("Contact missed mesh nodes. Reduce mesh_mm.")
        return weight/weight.sum()
    b=np.column_stack([contact(item) for item in ports])
    if np.linalg.matrix_rank(b)<len(ports):
        raise ValueError("Unresolved independent plane ports.")
    blocks=[]
    mounting={}
    for item in attachments:
        u=csc_matrix(contact(item)[:,None])
        extra=0.
        if "mount" in item:
            # External two-cylinder loop inductance, ignoring end fields and nearby planes.
            mount=item["mount"]
            pair,d,length=mount_geometry(mount,spec)
            separation=float(np.linalg.norm(pair[0]-pair[1]))
            if separation<=d:
                raise ValueError("Mounting vias overlap")
            extra=MU/np.pi*length*.001*np.arccosh(separation/d)
            mounting[item["name"]]=float(extra*1e12)
        blocks.append((u@u.T,_positive(item["r_ohm"],"shunt resistance"),
                       _number(item,"l_h",0)+extra,_number(item,"c_f",0)))
    if grid is None:
        start=_positive(spec["start_hz"],"start_hz")
        end=_positive(spec["stop_hz"],"stop_hz")
        points=spec["points"]
        if type(points)!=int or not 2<=points<=1001 or end<=start:
            raise ValueError("Use 2..1001 increasing positive samples.")
        f=np.geomspace(start,end,points)
    else:
        f=np.asarray(grid,float)
        if (not return_z or f.ndim!=1 or not 2<=len(f)<=4096 or not np.isfinite(f).all()
                or f[0]<=0 or np.any(np.diff(f)<=0)):
            raise ValueError("Use an increasing positive network frequency grid.")
    drive=np.array([_number(p,"current_A",float(i==0))*np.exp(1j*np.deg2rad(
        _number(p,"phase_deg",0,minimum=-360,maximum=360))) for i,p in enumerate(ports)])
    if not np.any(drive):
        raise ValueError("Provide a nonzero AC current.")
    probe=_positive(spec.get("field_hz",modes[0]),"field_hz")
    sample=int(np.abs(f-probe).argmin())
    copper=sheet_z(spec,board,f,r)
    zs=[]
    residual=0.
    for index,hz in enumerate(f):
        jw=2j*np.pi*hz
        sheet=copper[index]+jw*l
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
    result["mount_pH"]=mounting
    result["sheet_resistance_ohm"]=[float(copper.real[0]),float(copper.real[-1])]
    if spec.get("skin_effect"):
        result["warnings"]=["Parallel plates with one-sided slab skin impedance. No edge fringing, radiation or explicit barrel fields. Bare modes exclude loss and shunts."]
    if spec.get("routed_returns"):
        result["warnings"].append("Return sheets use common copper overlap. Contacts inject on nodes around openings. Stitch impedance is lumped.")
    if mounting:
        result["warnings"].append("Mount inductance uses isolated parallel cylinders. Verify return geometry and exclude double-counted ESL.")
    maps={}
    if spec.get("spreading_map"):
        squares=spreading(k,b[:,0])
        maps.update(R_mohm=1000*r*squares,L_pH=1e12*l*squares)
        result.update(max_spreading_mohm=float(maps["R_mohm"].max()),
                      max_spreading_pH=float(maps["L_pH"].max()))
        result["warnings"].append("Bare DC resistance and external inductance maps use a point sink at each mesh node. Peaks depend on mesh spacing.")
    if return_z:
        return f,z,result
    if out is not None:
        import meshio
        out=Path(out)
        data={f"mode_{i+1}":col/np.max(abs(col)) for i,col in enumerate(vectors.T)}
        data.update(maps)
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
        views=[("AC voltage magnitude (V)",abs(voltage)),("First bare mode",data["mode_1"])]
        if spec.get("spreading_map"):
            views.extend([("Point spreading resistance (mOhm)",data["R_mohm"]),("External inductance (pH)",data["L_pH"])])
        for label,field in views:
            values=field[tri].mean(axis=1)
            scale=(values-values.min())/max(np.ptp(values),1e-30)
            patches="".join(f'<polygon fill="hsl({220-210*t:.1f},75%,48%)" points="'+
                ' '.join(f'{u:.6g},{v:.6g}' for u,v in pts)+f'"><title>{value:.5g}</title></polygon>'
                for t,pts,value in zip(scale,xy[tri],values))
            plots+=f'<section><h3>{label}</h3>Blue {values.min():.4g} to red {values.max():.4g}<svg style="width:100%;max-height:420px" viewBox="{x} {y} {w-x} {d-y}">{patches}</svg></section>'
        path.write_text(path.read_text(encoding="utf8").replace("<main></main>",plots+"<main></main>"),encoding="utf8")
    return result
