"""Compare native edge elements against NGSolve/PARDISO and an analytic TEM line."""
from pathlib import Path
import json
import numpy as np
from emlab import wave,report,pml


def run(root=Path("runs/tem_order")):
    data=json.loads((root/"ngsolve.json").read_text())
    spec=data["spec"]
    f=np.array(spec["frequency_hz"])
    exact=np.exp(-2j*np.pi*f*np.sqrt(spec["er"])*spec["length_mm"]*.001/299792458.)
    rows={}
    lines={}
    for row in data["results"]+[wave.solve(dict(spec,element_order=i)) for i in (1,2)]:
        label="NGSolve order "+str(row["order"]) if "order" in row else "Native order "+str(row["element_order"])
        s=np.array(row["s_real"])+1j*np.array(row["s_imag"])
        error=abs(s[:,1,0]-exact)
        rows[label]=dict(unknowns=row.get("dofs",row.get("free_edges")),peak_S21_error=float(error.max()),
                         peak_S11=float(abs(s[:,0,0]).max()))
        lines[label]=np.log10(np.maximum(error,1e-16))
    for path in sorted(root.glob("fdtd_*/transfer.json")):
        row=json.loads(path.read_text())
        if not np.array_equal(row["frequency_hz"],f):
            raise ValueError("FDTD frequencies differ from TEM control")
        transfer=np.array(row["real"])+1j*np.array(row["imag"])
        label="openEMS voltage ratio "+str(row["step_mm"])+" mm"
        rows[label]=dict(peak_transfer_error=float(abs(transfer-exact).max()))
        lines[label]=np.log10(np.maximum(abs(transfer-exact),1e-16))
    rows["short_backed_PML"]=pml.control()
    rows["scope"]="Uniform TEM only. Compare errors at the reported unknown counts. Order conventions differ."
    (root/"comparison.json").write_text(json.dumps(rows,indent=2))
    report.render(root/"report.html","TEM control | native and NGSolve",rows,
                  [dict(name="Transmission error",x=f/1e9,xunit="GHz",yunit="log10 absolute",lines=lines)])
    return rows


if __name__=="__main__":
    print(run())
