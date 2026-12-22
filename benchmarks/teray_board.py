"""Construct the four-layer screening board and audit the native Maxwell mesh."""
from pathlib import Path
import json
import numpy as np
import sexpdata as sx
from skfem import Basis,ElementTetN1

from benchmarks.teray_fdtd import geometry
from emlab import cutout
from emlab.boardedit import _blank,_row


def prepare(root):
    rf_shapes,ground,plane,vias,mounts,errors=geometry(root)
    base=_blank(dict(size_mm=[49.16,16.71],foil_mm=[.035]*4,nets=["RF","GND"],
        dielectrics=[dict(thickness_mm=.254,er=3.66,tan_delta=.0037),
                     dict(thickness_mm=.203,er=4.2,tan_delta=.02),
                     dict(thickness_mm=.203,er=4.2,tan_delta=.02)]))
    def local(x,y):
        return round(x-4.94,6),round(12.11-y,6)
    def zone(layer,shape,index):
        if shape.interiors:
            raise ValueError("Unexpected interior")
        pts=_row("pts",*[_row("xy",*local(x,y)) for x,y in list(shape.exterior.coords)[:-1]])
        base.append(_row("zone",_row("net",index),_row("net_name","RF" if index==1 else "GND"),
                         _row("layer",layer),_row("polygon",pts),_row("filled_polygon",_row("layer",layer),pts)))
    for p in rf_shapes:
        zone("F.Cu",p,1)
    for p in ground.geoms:
        zone("F.Cu",p,2)
    for layer in ("In1.Cu","In2.Cu","B.Cu"):
        zone(layer,plane,2)
    for x,y,pad,hole in np.vstack((vias,mounts)):
        base.append(_row("via",_row("at",*local(x,y)),_row("size",round(pad,5)),_row("drill",round(hole,5)),
                         _row("layers","F.Cu","B.Cu"),_row("net",2)))
    board=root/"filter4.kicad_pcb"
    board.write_text(sx.dumps(base))
    return dict(board=str(board),bounds_mm=[.0825,.0825,49.0775,16.6275],nets=["RF"],reference_net="GND",
                mesh_mm=1.25,curve_tolerance_mm=.027,air_mm=1.5,large_mesh=True,max_tetrahedra=300000,
                max_free_edges=340000,frequency_hz=[9.571685e9,10.021435e9],port_mode="single",
                near_layers=["F.Cu","In1.Cu"],far_layers=["F.Cu","In1.Cu"],
                dc_isolated_ports=True,sidewalls="radiation")


def audit(root=Path("runs/teray")):
    spec=prepare(root)
    (root/"filter4.json").write_text(json.dumps(spec,indent=2))
    board,metal,holes,xy,tri=cutout._geometry(spec)
    mesh,xyz,cells,depths,media,tags=cutout._volume(board,spec,xy,tri,metal,holes)
    pec,coverage,barrels,center,faces,_=cutout._boundaries("GND",mesh,xyz,cells,depths,tags,metal,holes,{})
    basis=Basis(mesh,ElementTetN1())
    free=basis.complement_dofs(basis.get_dofs(facets=np.flatnonzero(pec)))
    _,ports,_=cutout._feeds(spec,mesh,basis,metal,depths,pec,center,faces,free,tags,media)
    if len(barrels)!=308 or len(ports)!=2:
        raise ValueError("Expected 304 vias and four mounting holes with two terminals")
    stats=dict(tets=len(cells),free_edges=len(free),barrels=len(barrels),ports=ports,copper=coverage)
    (root/"filter4_mesh.json").write_text(json.dumps(stats,indent=2))
    return stats


def simulate(root=Path("runs/teray"),refine=False):
    import skrf as rf
    spec=prepare(root)
    measured=rf.Network(str(root/"10GBPF.s2p"))
    spec["frequency_hz"]=measured.f[np.arange(1013,1214,20)].tolist()
    suffix="_refined" if refine else ""
    if refine:
        spec["refine"]=[dict(bounds_mm=[8.5,7.4,41.3,9.2],pitch_mm=.30)]
    result=cutout.solve(spec,bus=True)
    result.update(inputs=spec,scope="Board-edge feeds, estimated stack, lossless PEC. Unconverged screening mesh.")
    (root/f"filter4_result{suffix}.json").write_text(json.dumps(result,indent=2))
    s=np.array(result["s_real"])+1j*np.array(result["s_imag"])
    n=rf.Network(f=spec["frequency_hz"],s=s,z0=50)
    n.write_touchstone(str(root/f"native4{suffix}.s2p"),form="ri")
    print(n.s_db[:,1,0])
    return n


if __name__=="__main__":
    print(audit())
    simulate()
    simulate(refine=True)
    from benchmarks.history import refresh
    refresh()
