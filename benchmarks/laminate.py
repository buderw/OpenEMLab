"""XY refinement of a synthetic IPC board with prescribed component power and DC feedback."""
import csv
import json
from pathlib import Path

from emlab import ipc, report, solid


def run(out):
    out.mkdir(parents=True,exist_ok=True)
    spec=json.loads(Path("examples/laminate.json").read_text())
    ipc.solve(spec["board"],out/"import")
    spec["board"]=str(out/"import"/"imported.kicad_pcb")
    rows=[]
    for pitch in (.75,.5,.35,.25,.2):
        r=solid.solve(dict(spec,mesh_mm=pitch))
        t=r["thermal"]
        rows.append(dict(pitch_mm=pitch,nodes=t["thermal_nodes"],cells=t["thermal_tetrahedra"],
                         drop_mV=1000*r["drop_V"],peak_C=t["steady_peak_C"],
                         mean_C=t["components"]["U2"]["mean_C"],copper_W=t["copper_heat_W"],
                         component_W=t["component_heat_W"],film_W=t["film_heat_W"],
                         anchors_W=t["anchor_heat_W"],imbalance=t["relative_heat_balance"]))
    with (out/"refinement.csv").open("w",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    summary={"last change "+key:abs(rows[-1][key]-rows[-2][key]) for key in ("peak_C","mean_C","drop_mV")}
    summary.update(rows=rows,warnings=["Synthetic coupon. Only XY pitch varied. Through-thickness subdivisions, film coefficients and sources fixed."])
    charts=[dict(name=title,x=[r["cells"] for r in rows],xunit="tetrahedra",yunit=unit,
                 lines={key:[r[key] for r in rows] for key in keys})
            for title,unit,keys in [("Temperature","C",["peak_C","mean_C"]),
                                    ("Loop drop","mV",["drop_mV"]),
                                    ("Heat paths","W",["copper_W","component_W","film_W","anchors_W"])]]
    report.render(out/"report.html","Laminate mesh refinement",summary,charts)
    return rows


if __name__=="__main__":
    for row in run(Path("runs/laminate_refine")):
        print(row)
