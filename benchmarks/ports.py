"""Straight, homogeneous stripline comparison using a synthetic KiCad fixture."""
import json
from pathlib import Path
from time import perf_counter
import numpy as np
from emlab import cutout, network, pair, report


def run(out,include_gmsh=False):
    out.mkdir(parents=True,exist_ok=True)
    cfg=json.loads(Path("examples/port_control.json").read_text())
    cfg["frequency_hz"]=np.linspace(2e9,9e9,15).tolist()
    target=dict(kind="stripline",width_mm=.24,gap_mm=.56,height_mm=.15,top_height_mm=.15,
                length_mm=4,er=4.1,tan_delta=0,thickness_mm=0,rho_ohm_m=0,
                cells_per_height=24,frequency_hz=cfg["frequency_hz"])
    model=pair.solve(target)
    def modes(r):
        return network.T@(np.array(r["s_real"])+1j*np.array(r["s_imag"]))@network.T.T
    ref=modes(model)
    results=dict(impedance_diff_ohm=model["impedance_diff_ohm"],
                 assumptions="Synthetic lossless straight line. Independent 2D model with the same nominal cross section. No launch or hardware correlation.",
                 settings=cfg,control=target,studies={})
    curves={"2D reference":ref}
    studies=[
            ("Single return",dict(port_mode="single",near_layers=["In1.Cu","F.Cu"],far_layers=["In1.Cu","F.Cu"])),
            ("Split return",dict(port_mode="split")),
            ("Static profile, coarse",dict(cells_per_ply=1,edge_refinement_mm=[.075])),
            ("Static profile, refined",{}),
            ("Refined terminal impedance",dict(port_refinements=3))]
    if include_gmsh:
        common=dict(volume_mesher="gmsh",port_mode="wave",port_refinements=3,
                    mesh_mm=.46,cells_per_ply=2)
        ends=[dict(bounds_mm=[x,1.65,x+.23,3.35],z_mm=[-.03,.33],pitch_mm=.1)
              for x in (2.,5.77)]
        studies.extend([
            ("Gmsh baseline", common),
            ("Gmsh ends only", dict(common,refine=ends)),
            ("Gmsh along both traces", dict(common,refine=[
                dict(bounds_mm=[2,y-.23,6,y+.23],z_mm=[.06,.24],pitch_mm=.11)
                for y in (2.1,2.9)]))])
        results["mesh_warning"]="Check propagation as well as terminal convergence. A finer end face alone can increase error."
    for label,opts in studies:
        start=perf_counter()
        job=dict(cfg,**opts)
        if job.get("volume_mesher")=="gmsh":
            job.pop("edge_refinement_mm")
        r=cutout.solve(job)
        s=modes(r)
        curves[label]=s
        results["studies"][label]=dict(settings=job,quality=r["mesh"]["mean_ratio"],elapsed_s=perf_counter()-start,
            tetrahedra=r["mesh"]["tetrahedra"],max_relative_residual=r["max_relative_residual"],
            peak_complex_reflection_error=float(abs(s[:,0,0]-ref[:,0,0]).max()),
            peak_complex_transmission_error=float(abs(s[:,1,0]-ref[:,1,0]).max()))
    charts=[]
    for idx,key in enumerate(["Sdd11","Sdd21"]):
        charts.append(dict(name=key,x=np.array(cfg["frequency_hz"])/1e9,xunit="GHz",yunit="dB",
                           lines={k:network.db(v[:,idx,0]) for k,v in curves.items()}))
        charts.append(dict(name=key+" absolute complex error",x=np.array(cfg["frequency_hz"])/1e9,
                           xunit="GHz",yunit="magnitude",lines={k:abs(v[:,idx,0]-ref[:,idx,0]) for k,v in curves.items() if v is not ref}))
    report.render(out/"report.html","Synthetic straight stripline · feed and mesh sensitivity",results,charts)
    (out/"summary.json").write_text(json.dumps(results,indent=2,allow_nan=False),encoding="utf8")
    return results


if __name__=="__main__":
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument("--gmsh", action="store_true", help="include optional unstructured mesh studies")
    args=parser.parse_args()
    print(json.dumps(run(Path("runs/port_benchmark"),args.gmsh)["studies"],indent=2))
