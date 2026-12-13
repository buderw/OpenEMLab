"""Regenerate demonstration reports without starting a browser."""
from pathlib import Path
import html
import json
from .__main__ import arguments, run

STUDIES = [
    ("strobe","pair","pair_wideband","Uniform differential pair","100 mm microstrip with wideband dielectric"),
    ("cascade","cascade","cascade","Skew and impedance change","Two sections and 8 ps of intra-pair skew"),
    ("route","route","board_pair","KiCad differential pair","Geometry extracted from a synthetic board"),
    ("network","network","runs/cascade/channel.s4p","Imported four-port network","Round-trip of the cascaded Touchstone channel"),
    ("materials","pair","materials","Rough versus smooth copper","Asymmetric stripline with four dielectric plies and resin fill"),
    ("synthesis","pair","synthesis","Target differential impedance","Solve for nominal trace width at a fixed gap"),
    ("stackup","route","stackup","KiCad multilayer stripline","Extracted dielectric plies and separate trace and plane roughness"),
    ("mask","route","stackup_mask","Coated microstrip","KiCad outer-layer pair with planar solder mask"),
    ("timing","timing","lane","Eight-bit sampling window","6400 MT/s with illustrative receiver budgets"),
    ("trained","timing","lane_trained","Adjusted sampling window","Same channels with a 31.91 ps sampling shift"),
    ("audit","audit","audit","KiCad length and skew","DQ and DQS centerlines with via and package delays"),
    ("flight","timing","runs/audit/timing.json","KiCad flight-time eyes","Delay-only paths from the layout audit"),
    ("xtalk","timing","xtalk","Adjacent data aggressor","Quiet victim compared with a shifted PRBS aggressor"),
    ("board","board","board_vias","Voltage and current density","Two-layer PCB with a via pair and an isolated island"),
    ("copper","solid","all_copper","All named copper nets","Inspect the differential traces and reference planes in 3D"),
    ("solid","solid","solid_vias","Volumetric DC","3D conduction through copper thickness and plated barrels"),
    ("thermal","solid","thermal","Joule heating","Copper temperature with fixed terminals and effective cooling"),
    ("dc","dc","benchmarks/dc_loop.json","DC reference loop","5 A through full-width contacts"),
    ("pdn","pdn","pdn","PDN impedance","Source, planes, capacitors and package RLC"),
    ("wave","wave","wave","3D TEM verification","Tetrahedral FEM compared with analytic phase"),
    ("pair3d","pair3d","pair3d","3D four-port coupon","Experimental 5 mm microstrip with lumped feeds"),
    ("layered3d","pair3d","layered3d","Layered 3D stripline","Finite-thickness metal with surface impedance and multiple dielectrics"),
    ("cutout","cutout","cutout","Imported 3D reference","Straight KiCad pair with four local feeds"),
    ("transition","cutout","transition","Bends and via transition","Differential KiCad route through a shared plane opening"),
]


def command(folder,kind,src):
    path = src if "/" in src else f"examples/{src}.json"
    cmd=[kind,path,"-o","runs/"+folder]
    if kind in ("cascade","network","pair","route","pair3d","cutout"):
        cmd+=["--rate","6400"]
        if kind not in ("pair3d","cutout"):
            cmd+=["--tdr-ps","80"]
    if kind in ("board","dc"):
        cmd+=["--fields"]
    if kind=="cascade":
        cmd+=["--mask","examples/mask.json"]
    return cmd


def metric(result):
    if "thermal" in result:
        return f'{result["thermal"]["steady_peak_C"]:.2f} °C peak · illustrative cooling'
    if result.get("mesh_only"):
        return f'{result["mesh"]["tetrahedra"]:,} tetrahedra · {len(result["inventory"]["meshed_nets"])} nets'
    if "nyquist" in result:
        n=result["nyquist"]
        return f'{n["insertion_loss_dB"]:.3f} dB IL · {n["return_loss_near_dB"]:.2f} dB near RL at 3.2 GHz'
    if "data" in result:
        worst = min(min(row["setup_margin_ps"],row["hold_margin_ps"]) for row in result["data"].values())
        return f'{worst:+.2f} ps worst margin'+(" · sample closed" if any(
            row["left_open_ps"]==0 for row in result["data"].values()) else "")
    if "max_abs_data_skew_ps" in result:
        return f'{result["max_abs_data_skew_ps"]:.2f} ps maximum DQ skew'
    if "load_V" in result:
        return f'{result["load_V"]:.5f} V at load'
    if "peak_driving_mohm" in result:
        return f'{result["peak_driving_mohm"]:.2f} mΩ peak'
    return f'{result["max_phase_error_deg"]:.4f}° max phase error'


def dashboard():
    cards=""
    sections={"strobe":"Differential channels","materials":"Copper and dielectrics","timing":"Timing and layout",
              "board":"Power delivery and copper solids","wave":"Full-wave experiments"}
    for i,(folder,kind,src,title,desc) in enumerate(STUDIES):
        root=Path("runs")/folder
        result=json.loads((root/"summary.json").read_text(encoding="utf-8"))
        assert (root/"report.html").is_file()
        if folder in sections:
            cards+="<h2>"+sections[folder]+"</h2>"
        cards+=f'<article><small>{i+1:02} &nbsp; / &nbsp; {kind.upper()}</small><h3><a href="{folder}/report.html">{title} ↗</a></h3><p>{desc}</p><strong>{html.escape(metric(result))}</strong><footer>'
        for name,label in [("summary.json","Summary"),("channel.s4p","S4P"),("guide.s2p","S2P"),("sweep.csv","CSV"),("solid.vtu","VTU"),("field.vtu","Field VTU"),("matrices.csv","S/Y/Z"),("thermal.csv","Thermal CSV")]:
            if (root/name).exists():
                cards+=f'<a href="{folder}/{name}" download>{label}</a> '
        cards+="</footer></article>"
    Path("runs/index.html").write_text("""<!doctype html><html lang=en><meta charset=utf-8>
<meta name=viewport content="width=device-width,initial-scale=1"><title>OpenEMLab · Study library</title>
<style>body{margin:0 auto;padding:4vw;max-width:1180px;background:#eff4f8;color:#152f46;font:15px/1.45 system-ui}
header{background:#112e47;color:white;padding:32px;border-radius:18px}b{color:#74e1ce;letter-spacing:3px}
h1{font-size:clamp(30px,4vw,46px);margin:12px 0}main{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(310px,100%),1fr));gap:16px}
h2{grid-column:1/-1;margin:20px 0 0}h3{margin:10px 0;font-size:19px}article{background:white;padding:22px;border-radius:14px;border:1px solid #d5e1eb;display:flex;flex-direction:column}
article:hover{border-color:#0d817c}a{color:inherit;text-decoration:none}a:hover{text-decoration:underline}p{margin:0 0 18px;color:#49627b}
strong{margin-top:auto}small,footer{color:#046c66;font-weight:600}footer{margin-top:18px;font-size:14px}footer a{margin-right:12px}
</style><header><b>OPENEMLAB &nbsp; / &nbsp; 0.3</b><h1>Study library</h1>Local engineering preview · Synthetic designs · Select a study title to inspect the results.<br><a style="color:#86e4d1" href="../docs/catalog/coverage.html">Explore vendor feature coverage ↗</a></header>
<main>"""+cards+"""</main><p>Losses are positive dB. Timing budgets are illustrative. No DDR5 compliance claim.</p></html>""",encoding="utf-8")


if __name__=="__main__":
    for folder,kind,src,*_ in STUDIES:
        run(arguments(command(folder,kind,src)))
    dashboard()
