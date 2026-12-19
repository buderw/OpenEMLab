"""Compare compact cooler models with identical board, TIM, power and local air maps."""
from pathlib import Path
import csv
import json

from emlab import ipc, report, solid


def run(out):
    out.mkdir(parents=True,exist_ok=True)
    spec=json.loads(Path("examples/assembly_heat.json").read_text())
    ipc.solve(spec["board"],out/"import")
    spec["board"]=str(out/"import"/"imported.kicad_pcb")
    t=spec["thermal"]
    cases={"Fixed resistance":dict(ambient_K_W=15),
           "Plate fins":dict(plate_fins=dict(width_mm=25,depth_mm=10,height_mm=10,
                            thickness_mm=.6,count=14,h_W_m2K=36,conductivity_W_mK=180)),
           "Cold plate":dict(cold_plate=dict(ua_W_K=.8,flow_kg_s=.001,
                            specific_heat_J_kgK=4100,inlet_C=22))}
    series={}
    rows=[]
    for label,design in cases.items():
        t["heatsinks"]["HS1"]=dict(design,capacity_J_K=2)
        result=solid.solve(spec)["thermal"]
        sink=result["heatsinks"]["HS1"]
        series[label]=result["junction_history_C"]["U1"]
        rows.append(dict(model=label,board_peak_C=result["steady_peak_C"],
                    U1_C=result["components"]["U1"]["junction_C"],
                    U2_C=result["components"]["U2"]["junction_C"],
                    sink_C=sink["temperature_C"],sink_W=sink["rejected_W"],
                    film_W=result["film_heat_W"],energy_error=result["energy"]["relative_error"]))
    with (out/"comparison.csv").open("w",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    grid=[i*t["transient"]["dt_s"] for i in range(t["transient"]["steps"]+1)]
    report.render(out/"report.html","Shared cooling comparison",
        dict(steady=rows,models=cases,warnings=[
            "Synthetic inputs. The liquid inlet is 22 C and the air sink reference is 25 C.",
            "All sinks have the same assumed heat capacity. Flow and film coefficients are prescribed."]),
        [dict(name="U1 junction",x=grid,xunit="s",yunit="°C",lines=series)])
    return rows


if __name__=="__main__":
    run(Path("runs/assembly_cooling"))
