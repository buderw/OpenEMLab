"""Native Maxwell check of the AISLER matching neck and capacitive pad."""
import json
from pathlib import Path

import numpy as np
import sexpdata as sx
import shapely as sh
import skrf as rf

from benchmarks.aisler_vna import PCB, fetch
from emlab import cutout
from emlab.board import Board, _fill, _get, _items
from emlab.boardedit import _blank, _row


def prepare(root):
    root.mkdir(parents=True,exist_ok=True)
    original=Board(dict(board=str(fetch(root,PCB))))
    original.build({"/RF_TRACE"})
    box=sh.box(9.2,13.02,11.2,14.98)
    zone,=[z for z in _items(original.root,"zone") if not _get(z,"keepout")]
    for layer in original.layers[:3]:
        area=sh.union_all(_fill(zone,layer)).intersection(box).area
        if not np.isclose(area,box.area if layer=="In2.Cu" else 0):
            raise ValueError("Changed ground clearance")
    # Cut just inside the narrow strip to exclude the pad's coincident edge.
    signal=original.copper["/RF_TRACE","F.Cu"].intersection(sh.box(9.201,13,11.3,15))
    if signal.geom_type!="Polygon" or signal.interiors:
        raise ValueError("Unexpected transition geometry")
    board=_blank(dict(size_mm=[20,20],foil_mm=[.04,.035],nets=["RF","GND"],
                      dielectrics=[dict(thickness_mm=.371,er=4.3,tan_delta=.013)]))
    stack=_get(_get(board,"setup"),"stackup")
    dielectric=stack[2]
    _get(dielectric,"thickness")[1]=.171
    dielectric.extend([sx.Symbol("addsublayer"),_row("thickness",.2),
                       _row("epsilon_r",4.6),_row("loss_tangent",.012)])
    for i,(net,layer,shape) in enumerate([("RF","F.Cu",signal),("GND","B.Cu",box)],1):
        pts=_row("pts",*[_row("xy",x,y) for x,y in list(shape.exterior.coords)[:-1]])
        board.append(_row("zone",_row("net",i),_row("net_name",net),_row("layer",layer),
                          _row("polygon",pts),_row("filled_polygon",_row("layer",layer),pts)))
    path=root/"matching.kicad_pcb"
    path.write_text(sx.dumps(board))
    return path


def run(root=Path("runs/aisler")):
    path=prepare(root)
    samples=[]
    for pitch in (.24,.16,.12):
        spec=dict(board=str(path),nets=["RF"],reference_net="GND",bounds_mm=[9.201,13.02,11.2,14.98],
                  air_mm=.9,mesh_mm=pitch,air_cells=2,cells_per_ply=1,
                  frequency_hz=[1e9,5e9,10e9,15e9,20e9],sidewalls="radiation",
                  port_mode="quasi_tem",near_layers=["F.Cu","B.Cu"],far_layers=["F.Cu","B.Cu"])
        result=cutout.solve(spec,bus=True)
        s=np.array(result["s_real"])+1j*np.array(result["s_imag"])
        base=root/f"matching_{pitch}"
        rf.Network(f=spec["frequency_hz"],s=s,z0=50).write_touchstone(str(base)+".s2p",form="ri")
        result.update(inputs=spec,scope="Neck to trace only. Omits coax, solder pad, castellations, lateral ground and fence.")
        if samples:
            result["peak_complex_change"]=float(np.max(abs(s-samples[-1])))
        samples.append(s)
        Path(str(base)+".json").write_text(json.dumps(result,indent=2))
        print(pitch,result["mesh"]["tetrahedra"],result.get("peak_complex_change"))
    return samples


def native(root=Path("runs/aisler")):
    """Original six-layer layout, limited to the locally shielded transition."""
    root.mkdir(exist_ok=True,parents=True)
    spec=dict(board=str(fetch(root,PCB)),bounds_mm=[9.201,13.02,11.2,14.98],
              mesh_mm=.23,air_mm=.9,nets=["/RF_TRACE"],reference_net="GND",
              frequency_hz=[1e9,5e9,10e9,15e9,20e9],port_mode="single",
              reduce_to_reference_planes=True,finite_foil=True,
              foil_fill={"In1.Cu":dict(er=4.3,tan_delta=.013)},
              near_layers=["F.Cu","In2.Cu"],far_layers=["F.Cu","In2.Cu"],sidewalls="radiation")
    result=cutout.solve(spec,bus=True)
    result.update(inputs=spec,scope="Native matching section only. Connector and castellated slots outside window.")
    s=np.array(result["s_real"])+1j*np.array(result["s_imag"])
    rf.Network(f=spec["frequency_hz"],s=s,z0=50).write_touchstone(str(root/"native.s2p"),form="ri")
    (root/"native.json").write_text(json.dumps(result,indent=2))
    return result


if __name__=="__main__":
    run()
    native()
    from benchmarks.history import refresh
    refresh()
