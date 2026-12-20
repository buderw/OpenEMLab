"""Regenerate demonstration reports without starting a browser."""
from importlib.util import find_spec
from pathlib import Path
import html
import json
from .__main__ import arguments, run

STUDIES = [
    ("layout","layout","layout","PCB layout explorer","Select nets, pins, port roles and 3D windows"),
    ('buildup', 'buildup', 'buildup', 'Stackup and lamination', 'Review layer sequence and manufacturing stages'),
    ('boardedit', 'boardedit', 'boardedit', 'PCB geometry editor', 'Change routing and via lands and measure distances on the edited board'),
    ("fabcheck","fabcheck","fabcheck","Manufacturing rules","Check fabrication constraints and generate KiCad rules"),
    ("cadbridge","cadbridge","cadbridge","Planar CAD import","Inspect instanced artwork and simplification changes"),
    ("allegro","allegro","allegro","Allegro route bridge","Synthetic CSV with explicit stack and reference assumptions"),
    ("odb","odb","odb","ODB++ copper import","Single-step planar archive and explicit stack"),
    ('gerber', 'gerber', 'gerber', 'Gerber X2 artwork', 'Named planar copper, flashes, traces and clearances'),
    ("ipc_clearances","ipc","ipc_clearances","IPC-2581 flashed voids","Check repeated openings and overlapping clearance strokes"),
    ("ipc_negative","ipc","ipc_negative","IPC-2581 negative plane","Reconstruct a named plane inside the board profile"),
    ("ipc_extended","ipc","ipc_extended","IPC-2581 plane clearances","Check retained lands and clearance voids"),
    ("ipc_vias","ipc","ipc_vias","IPC-2581 connectors and vias","Check pins, drill spans and copper areas"),
    ('antipads', 'ipc', 'antipads', 'Inner antipad import', 'Inspect land removal and circular plane clearances on a four-layer IPC board'),
    ("laminate","solid","laminate","Board temperature","Copper, resin and dielectric heat flow with component power"),
    ('warpage', 'warpage', 'warpage', 'Assembly bow', 'Track layer stress through bonding and cooling'),
    ('thermobow', 'thermobow', 'thermobow', 'Temperature-driven bow', 'Apply a cooling solution to layered board bending'),
    ('vibration', 'vibration', 'vibration', 'Board vibration and shock', 'Estimate modal response under vibration and impact'),
    ('enclosure', 'enclosure', 'enclosure', 'Enclosure air streams', 'Compare heater locations under prescribed flow'),
    ('airflow', 'airflow', 'airflow', 'Pressure-driven cooling', 'Shallow lateral flow, buoyancy and localized restrictions'),
    ('duct', 'duct', 'duct', '3D duct and chip cooling', 'Staggered Stokes flow coupled to solid and fluid heat transport'),
    ("assembly_heat","solid","assembly_heat","Junctions and shared heatsink","Apply a power map, cooling zones and thermal interfaces to an IPC board"),
    ("component_heat","solid","component_heat","Component heating","Steady temperature and transient energy from prescribed component power"),
    ("ipc_heat","solid","ipc_heat","IPC-2581 electrothermal","Import materials and plated vias, solve voltage drop and copper temperature"),
    ("ipc_dc","board","ipc_vias_dc","DC on imported IPC-2581","Five ampere load between connector pins"),
    ("channels","osfp","channels","Variable lane count","Set the number of coupled differential pairs and export full and differential Touchstone networks"),
    ("osfp","osfp","osfp","Eight pairs to a connector","Coupled KiCad traces and a synthetic connector"),
    ("hybrid","osfp","hybrid","Hybrid eight-pair route","Automatically bound a via bank and join two uniform line sections"),
    ("bank3d","osfp","bank3d","32-port full-wave window","Three frequency samples on a short eight-pair coupon"),
    ("strobe","pair","pair_wideband","Uniform differential pair","100 mm microstrip with wideband dielectric"),
    ("cascade","cascade","cascade","Skew and impedance change","Two sections and 8 ps of intra-pair skew"),
    ("deembed","deembed","deembed","Remove a characterized fixture","Recover the short fanout and leg skew after removing the main board"),
    ("escalate","escalate","escalate","Layout to channel checks","Escalate geometry findings into a routed pair and Maxwell simulation"),
    ("autopair","autopair","autopair","Hybrid differential route","Detect bends and vias, solve local 3D windows and join the uniform lines"),
    ("route","route","board_pair","KiCad differential pair","Geometry extracted from a synthetic board"),
    ("network","network","runs/cascade/channel.s4p","Imported four-port network","Round-trip of the cascaded Touchstone channel"),
    ('review', 'review', 'review', 'Channel review', 'Compare saved runs, check changes and export Word tables'),
    ("multiport","network","examples/multiport.s8p","Select a pair from eight ports","Touchstone 2.0 with matched unused ports"),
    ("campaign","campaign","campaign","Compare selected channels","Two differential pairs and a coupling path from one eight-port file"),
    ('cable', 'cable', 'cable', 'Cable coupling', 'Estimate multiconductor coupling from a wire cross section'),
    ('serial', 'serial', 'serial', 'Serial link profiles', 'Check both directions against user limits at the selected symbol rate'),
    ("filters","filters","filters","Filter and matching synthesis","Compare passive, active, sampled and digital low-pass networks"),
    ("condition","condition","condition","Network conditioning","Moving average, sampled passivity and negative-time screening"),
    ("materials","pair","materials","Rough versus smooth copper","Asymmetric stripline with four dielectric plies and resin fill"),
    ('weave', 'weave', 'weave', 'Weave skew', 'Sweep routing angle and lateral offset'),
    ("library","pair","library","Dielectric library","Multi-pole Debye and tabulated dispersion with fabrication checks"),
    ("boardsearch","optimize","boardsearch","Cooling and support response","Share plate thickness between thermal bow and modal checks"),
    ("corners","experiment","corners","Width and gap sweep","Find a feasible design at 3.2 GHz"),
    ('optimize', 'optimize', 'optimize', 'Constrained design search', 'Find verified candidates with a Gaussian process across dielectric corners'),
    ("yield","experiment","yield","Manufacturing tolerances","24 seeded draws of Dk and trace width"),
    ("synthesis","pair","synthesis","Target differential impedance","Solve for nominal trace width at a fixed gap"),
    ("stackup","route","stackup","KiCad multilayer stripline","Extracted dielectric plies and separate trace and plane roughness"),
    ("mask","route","stackup_mask","Coated microstrip","KiCad outer-layer pair with planar solder mask"),
    ("timing","timing","lane","Eight-bit sampling window","6400 MT/s with illustrative receiver budgets"),
    ("trained","timing","lane_trained","Adjusted sampling window","Same channels with a 31.91 ps sampling shift"),
    ("training","timing","training","Quantized lane training","Bounded strobe and per-bit delay taps"),
    ("poweraware","poweraware","poweraware","Power-aware timing","Compare quiet data with shared rail and return disturbances"),
    ("memory","memory","memory","Rank and byte-lane timing","Read training, write leveling and command timing at two ranks"),
    ('burst', 'burst', 'burst', 'Memory command schedule', 'Rank turnarounds, bank timing and data bus occupancy'),
    ('memorycheck', 'memorycheck', 'memorycheck', 'Memory routing and supply noise', 'Compare planned and routed timings with a supply guardband'),
    ('scope', 'scope', 'scope', 'Golden waveform checks', 'Screen multiple CSV traces against a reference'),
    ("serialrx","serial","serialrx","Serial screen and receiver","Run the same lane maps through channel and statistical checks"),
    ("receiver","receiver","receiver","Receiver equalization","Decision feedback selected on PRBS7 and checked on PRBS10"),
    ('statistical', 'statistical', 'statistical', 'Statistical PAM4 receiver', 'Compare single-pulse ISI, jitter, equalization and Gaussian noise'),
    ("buffer","ibis","buffer","IBIS output screening","Model pin matching, static I/V and three lumped-load corners"),
    ("eye","timing","eye","Eye masks and error estimates","Sampled pattern, Gaussian noise and jitter"),
    ("schematic","schematic","schematic","Schematic checks","Component pin and bus verification"),
    ("ipc","ipc","ipc","IPC-2581 plane import","Check translated copper geometry and stackup"),
    ("rules","rules","rules","KiCad routing checks","Clearance, reference coverage and parallel exposure"),
    ("audit","audit","audit","KiCad length and skew","DQ and DQS centerlines with via and package delays"),
    ("flight","timing","runs/audit/timing.json","KiCad flight-time eyes","Delay-only paths from the layout audit"),
    ("xtalk","timing","xtalk","Adjacent data aggressor","Quiet victim compared with a shifted PRBS aggressor"),
    ("board","board","board_vias","Voltage and current density","Two-layer PCB with a via pair and an isolated island"),
    ('diegrid', 'diegrid', 'diegrid', 'On-die power grid', 'Two rail RC transients with multiple bumps and spatial current loads'),
    ('powergrid', 'powergrid', 'powergrid', 'Multi-board DC', 'Reduce two PCB meshes and link the rails'),
    ('boardheat', 'powergrid', 'boardheat', 'Connected board heating', 'Allocate cell currents and iterate copper loss and cooling'),
    ("dc_batch","experiment","dc_batch","DC load sweep","CSV-driven load and plating cases"),
    ("rails","rails","rails","Multi-rail DC delivery","Remote sense, phase sharing and bounded load stress"),
    ("circuit","circuit","circuit","Circuit response","Operating point, AC, noise and time domain"),
    ("planes","planes","planes","Power plane resonances","Impedance and modes extracted from KiCad pours"),
    ('broadplane', 'planes', 'broadplane', 'Broadband power planes', 'Map current spreading, skin effect, roughness and mounting inductance'),
    ('interposer', 'interposer', 'interposer', 'PCB to package PDN', 'Select capacitors against die impedance using coupled terminal networks'),
    ("reliability","reliability","reliability","Mission profile","Illustrative stress, thermal cycling and current-density damage"),
    ("mission","mission","mission","Transient rail and package","Coupled temperature, voltage and power under changing loads"),
    ("package","package","package","Package heat extraction","Two dies, solder bumps, thermal wires and a tiled board"),
    ("cooling","cooling","cooling","Cooling circuit","Pump and fan speed sweep through a heat exchanger"),
    ("heatnet","heatnet","heatnet","Package thermal network","Mode changes, power control and cooling"),
    ("copper","solid","all_copper","All named copper nets","Inspect the differential traces and reference planes in 3D"),
    ("solid","solid","solid_vias","Volumetric DC","3D conduction through copper thickness and plated barrels"),
    ("thermal","solid","thermal","Joule heating","Copper temperature with fixed terminals and effective cooling"),
    ("feedback","solid","feedback","Electrothermal feedback","Temperature-dependent resistivity and DC redistribution"),
    ("dc","dc","benchmarks/dc_loop.json","DC reference loop","5 A through full-width contacts"),
    ("pdn","pdn","pdn","PDN impedance","Source, planes, capacitors and package RLC"),
    ("decaps","pdn","decaps","Decoupling selection","Search capacitor locations and parts against cost and impedance limits"),
    ('regulator', 'pdn', 'regulator', 'Regulator output and passive data', 'Small-signal phase inductance and tabulated capacitor impedance'),
    ("cosim","cosim","cosim","Switched regulator feedback","Couple remote sensing, digital control and thermal drift"),
    ("powerchain","powerchain","powerchain","Regulator tree","Map multiphase and linear supplies to extracted branches"),
    ("busbar","busbar","busbar","Busbar return paths","Rank parallel plate returns under skin and proximity effects"),
    ("magnetics","magnetics","magnetics","Transformer design","Check flux and winding losses over a switching cycle"),
    ("harmonic","harmonic","harmonic","Harmonic balance","Mix a small signal with a nonlinear periodic drive through a two-port"),
    ("wave","wave","wave","3D TEM verification","Tetrahedral FEM compared with analytic phase"),
    ("workflow","workflow","workflow","Linked model sweep","Pass winding loss to a thermal model and filter the results"),
    ("charging","charging","charging","Insulation charging","Track stored charge and threshold discharge events"),
    ("rfscene","rfscene","rfscene","Platform radio channels","Sample moving radio links and reflected paths"),
    ("assembly3d","assembly3d","assembly3d","Populated board assembly","Check interference and heat flow through fitted solids"),
    ("jobqueue","jobqueue","jobqueue","Parameter queue","Run prioritized busbar cases and collect ordered results"),
    ("pdnedit","pdnedit","pdnedit","Power layout edits","Inspect and repair copper then compare voltage drop"),
    ("rom","rom","rom","Reduced RC network","Compare a full network and a reduced circuit model"),
    ("electromotor","electromotor","electromotor","Motor transient","Track winding current and rotor motion"),
    ("scatter","scatter","scatter","Scattering and wire modes","Compare physical optics and thin-wire current modes"),
    ("foil","foil","foil","Surface impedance","Compare graded conductivity and empirical foil loss"),
    ("package3d","package3d","package3d","Package interconnects","Extract a wire model and simulate the annotated circuit"),
    ("powerfault","powerfault","powerfault","Power tree changes","Check voltage and dependency effects of single faults"),
    ("flex","flex","flex","Rigid-flex bending","Track layer strain through changing stack regions"),
    ("heatcontrol","heatcontrol","heatcontrol","Thermal control","Switch power maps using feedback from thermal sensors"),
    ("planarfilter","planarfilter","planarfilter","Distributed low-pass filter","Synthesize stepped-impedance routing and inspect its response"),
    ("amilink","ami","amilink","Differential channel to AMI","Use a selected four-port path from a multiport extraction"),
    ("ami","ami","ami","Algorithmic channel models","Compare Init processing and streaming waveforms"),
    ("prism","prism","prism","Prismatic package mesh","Extract DC resistance and steady heat from bonded tiles"),
    ("mcad","mcad","mcad","Mechanical CAD heat flow","Mesh STEP and IGES parts for conduction"),
    ("codesign","codesign","codesign","Rail schematic and routing","Recalculate a loaded supply after copper edits"),
    ("touchcell","touchcell","touchcell","Touch sensor","Compare capacitance with and without a grounded finger"),
    ("particle","particle","particle","Particle trajectories","Integrate motion through prescribed electromagnetic fields"),
    ("linkmargin","linkmargin","linkmargin","Channel margin screening","Compare channel paths and interference under explicit limits"),
    ("thermalblock","thermalblock","thermalblock","Reusable thermal block","Extract a geometry-free thermal matrix for fixed cooling"),
    ("ibispkg","ibispkg","ibispkg","IBIS package model","Export a pin-mapped package network"),
    ("planarwave","planarwave","planarwave","Planar wave network","Solve a parallel-plate layout with wave and terminal excitation"),
    ("pads","pads","pads","PADS ASCII routing","Import and check straight route coupons"),
    ("defgrid","defgrid","defgrid","IC power routing","Solve a DEF power stripe network"),
    ("multipole","multipole","multipole","Multipole electrostatics","Compare hierarchical capacitance extraction with direct interactions"),
    ("correlation","correlation","correlation","Measurement correlation","Compare complex S-parameters and delay against a holdout"),
    ("portstudy_edges","portstudy","portstudy_edges","Via edge refinement","Test via scattering across four meshes with local copper edge refinement"),
    ("portstudy","portstudy","portstudy","3D port convergence","Check a straight control across mesh refinements"),
    ("wavecell","wavecell","wavecell","Periodic wave cell","Resolve reflected and transmitted power with absorbing layers"),
    ("fieldwire","fieldwire","fieldwire","Wire emissions and pickup","Inspect cable susceptibility and far-field radiation"),
    ('rfarray', 'rfarray', 'rfarray', 'Finite arrays and link budgets', 'Import element patterns, steer arrays and evaluate interference'),
    ('cavity', 'cavity', 'cavity', '3D cavity spectrum', 'Solve PEC resonances and inspect modal field shapes'),
    ('shunt', 'wave', 'shunt', 'Embedded RLC surface', 'Check a loaded TEM guide against analytic scattering and absorption'),
    ("fdtd","fdtd","fdtd","Time-domain shielding","Normal incidence through layered media with field playback"),
    ("pair3d","pair3d","pair3d","3D four-port coupon","Experimental 5 mm microstrip with lumped feeds"),
    ("rfheat","rfheat","rfheat","RF electrothermal feedback","Per-face conductor loss and dielectric heating under three tones"),
    ("macromodel","macromodel","macromodel","Four-port vector fit","Passivity, state-space pulse replay and SPICE export"),
    ("layered3d","pair3d","layered3d","Layered 3D stripline","Finite-thickness metal with surface impedance and multiple dielectrics"),
    ("wave_port","cutout","wave_port","Vector wave ports","Frequency-dependent modes and projection error on a coupled microstrip"),
    ("port_refined","cutout","port_refined","Stripline port refinement","Compare transverse impedance estimates at successive mesh levels"),
    ("port_control","cutout","port_control","Stripline port control","Two reference planes with an electrostatic feed profile"),
    ("cutout","cutout","cutout","Imported 3D reference","Straight KiCad pair with four local feeds"),
    ("rough_transition","cutout","rough_transition","Routed copper loss","First-order trace, plane and barrel losses versus smooth copper"),
    ("refine","compare","refine","Automatic XY refinement","Track successive changes and require two stable refinements"),
    ('wavecheck', 'compare', 'wavecheck', 'Wave profile convergence', 'Check mesh and port refinement separately'),
    ('edgecheck', 'compare', 'edgecheck', 'Edge-refined port study', 'Check final transverse corrections on three separate XY meshes'),
    ("compare","compare","compare","Mesh and domain sensitivity","Check lateral spacing, through-thickness resolution and air independently"),
    ("transition","cutout","transition","Bends and via transition","Differential KiCad route through a shared plane opening"),
]


if find_spec("gmsh") is None:
    STUDIES = [row for row in STUDIES if row[1]!="mcad"]


def command(folder,kind,src):
    path = src if "/" in src else f"examples/{src}.json"
    cmd=[kind,path,"-o","runs/"+folder]
    if kind in ("cascade","network","pair","route","pair3d","cutout","deembed"):
        cmd+=["--rate","6400"]
        if folder=="multiport":
            cmd+=["--order","1","3","5","7"]
        elif kind not in ("pair3d","cutout"):
            cmd+=["--tdr-ps","80"]
    if kind in ("board","dc"):
        cmd+=["--fields"]
    if kind=="cascade":
        cmd+=["--mask","examples/mask.json"]
    return cmd


def metric(result):
    if "headline" in result:
        return result["headline"]
    if result.get("thermal_only"):
        return f'{result["thermal"]["steady_peak_C"]:.2f} °C peak board temperature'
    if "pair_candidates" in result:
        return f'{result["net_count"]} nets and {len(result["pair_candidates"])} possible pairs'
    if "signal_count" in result and "source_units" in result:
        return f'{result["signal_count"]} signals from CSV'
    if "synthetic_connector" in result:
        if "worst_nyquist_IL_dB" in result:
            return f"{result['worst_nyquist_IL_dB']:.3f} dB worst IL at Nyquist"
        return "Nyquist outside sweep"
    if "validation_errors" in result:
        return f'{result["validation_errors"]} errors in {result["validation_bits"]} validation bits'
    if "violation_steps" in result:
        return f'{result["peak_C"]:.2f} °C peak · {result["min_load_V"]:.4f} V minimum'
    if "switching_failures" in result:
        return f'{result["quiet_failures"]} quiet failures · {result["switching_failures"]} with switching'
    if "passive_cutoff_dB" in result:
        return f'{result["passive_cutoff_dB"]:.3f} dB at cutoff'
    if "peak_wall_C" in result:
        return f'{result["peak_wall_C"]:.2f} °C peak wall temperature'
    if "failed_groups" in result:
        return f'{result["failed_groups"]} of {len(result["groups"])} groups failed'
    if "state_count" in result:
        return f'{result["state_count"]} states · {result["peak_complex_error"]:.4g} peak complex error'
    if "min_swing_V" in result:
        return f'{result["min_swing_V"]:.3f} V minimum swing'
    if "conditioning" in result:
        return f'{result["conditioning"]["peak_complex_change"]:.4g} peak complex change'
    if "variants" in result:
        return f'{result["variants"]} named channel variants'
    if "min_shielding_dB" in result:
        return f'{result["min_shielding_dB"]:.2f} dB minimum shielding'
    if "max_damage" in result:
        return f'{result["max_damage"]:.3f} peak damage index'
    if "copper_area_mm2" in result:
        return f'{result["net_count"]} nets imported'
    if "cases" in result:
        return f'{result["passing"]} of {result["cases"]} cases meet all limits'
    if "min_load_V" in result:
        return f'{result["min_load_V"]:.3f} V minimum nominal load voltage'
    if "first_mode_MHz" in result:
        return f'{result["first_mode_MHz"]:.2f} MHz first bare mode'
    if "peak_C" in result:
        return f'{result["peak_C"]:.2f} °C peak'
    if "dc_output_V" in result:
        return f'{result["dc_output_V"]:.3f} V DC output'
    for key in ("violation_count","finding_count"):
        if key in result:
            return f'{result[key]} findings'
    if "decap_search" in result:
        d=result["decap_search"]
        return f'{d["passing"]} of {d["evaluated"]} pass · selected {d["count"]} for {d["cost_cents"]} cents'
    if "stable_both" in result.get("refinement",{}):
        return "XY and wave targets reached" if result["refinement"]["stable_both"] else "Refinement checks incomplete"
    if "refinement" in result:
        return "XY target reached" if result["refinement"]["stable_xy"] else "XY target not reached"
    if "outside_targets" in result:
        return f'{result["outside_targets"]} of {result["studies"]-1} comparisons outside targets'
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
    if "worst_insertion_loss_dB" in result:
        return f'{result["worst_insertion_loss_dB"]:.2f} dB worst insertion loss'
    return f'{result["max_phase_error_deg"]:.4f}° max phase error'


def dashboard():
    cards=""
    sections={"layout":"Layout and interchange","osfp":"Differential channels","materials":"Copper and dielectrics","timing":"Timing and layout",
              "board":"Power delivery and copper solids","wave":"Full-wave experiments"}
    for i,(folder,kind,src,title,desc) in enumerate(STUDIES):
        root=Path("runs")/folder
        result=json.loads((root/"summary.json").read_text(encoding="utf-8"))
        assert (root/"report.html").is_file()
        if folder in sections:
            cards+="<h2>"+sections[folder]+"</h2>"
        cards+=f'<article><small>{i+1:02} &nbsp; / &nbsp; {kind.upper()}</small><h3><a href="{folder}/report.html">{title} ↗</a></h3><p>{desc}</p><strong>{html.escape(metric(result))}</strong><footer>'
        for name,label in [("summary.json","Summary"),("convergence.csv","Convergence"),("correlation.csv","Correlation"),("thermal_block.json","Terminal model"),("package.pkg","IBIS package"),("design.kicad_pcb","Board"),("trajectories.vtu","Trajectories"),("impulse.csv","Impulse"),("prism.vtu","Wedges"),("surface.vtu","Surface mesh"),("filter.kicad_pcb","Filter board"),("filter.s2p","Filter network"),("impedance.json","Surface impedance"),("channel.s2p","Two-port"),("windows.csv","Local windows"),("rom.json","Reduced RC"),("rom.mat","MATLAB data"),("assembly.vtu","Assembly VTU"),("fabrication.kicad_dru","KiCad rules"),("sidebands.csv","Sidebands"),("planar.geojson","Polygons"),("rails.json","Rail model"),("checks.csv","Checks"),("pattern.csv","Pattern"),("edited.kicad_pcb","Edited PCB"),
                           ("buildup.kicad_pcb","Stackup PCB"),("review.docx","Word"),("review.csv","Checks"),
                           ("review.sqlite","SQLite"),("selected.json","Selected studies"),("solver.jsonl","Solver log"),("die.cir","Die RC"),("driven.cir","Transient deck"),("assembly.cir","SPICE"),("progress.json","Convergence"),("channel.s32p","S32P"),("ports.csv","Ports"),("crosstalk.csv","Crosstalk"),("channel.s4p","S4P"),("channel.ts","TS 2.0"),("guide.s2p","S2P"),("sweep.csv","CSV"),("solid.vtu","VTU"),("field.vtu","Field VTU"),("matrices.csv","S/Y/Z"),("thermal.csv","Thermal CSV"),("comparison.csv","Differences"),("populations.csv","Populations"),("cases.csv","Cases"),("violations.csv","Violations"),("stackup.csv","Plies"),("rails.cir","SPICE"),("tree.svg","Power paths"),("findings.csv","Findings"),("plane.vtu","Plane VTU"),("modes.vtu","Mode VTU"),("flow.vtu","Flow VTU"),("connections.svg","Loop schematic"),("transient.csv","Transient"),("circuit.cir","SPICE"),("fields.csv","Fields"),("variants.csv","Variants"),("imported.kicad_pcb","KiCad"),("memory.csv","Timing"),("paths.csv","Paths"),("model.cir","SPICE"),("state.json","State space"),("heatnet.json","Thermal model"),("interconnects.csv","Interconnects"),("digital.json","Digital"),("active.cir","Active"),("passive.cir","Passive"),("switched.cir","Switched"),("matching.cir","Match")]:
            if (root/name).exists():
                cards+=f'<a href="{folder}/{name}" download>{label}</a> '
        if kind=="osfp":
            for key in ("channel_file","differential_file"):
                file=result.get(key)
                if file and file not in ("channel.s4p","channel.s32p") and (root/file).is_file():
                    cards+=f'<a href="{folder}/{html.escape(file)}" download>{html.escape(file)}</a> '
        cards+="</footer></article>"
    Path("runs/index.html").write_text("""<!doctype html><html lang=en><meta charset=utf-8>
<meta name=viewport content="width=device-width,initial-scale=1"><title>OpenEMLab · Study library</title>
<style>body{margin:0 auto;padding:4vw;max-width:1180px;background:#eff4f8;color:#152f46;font:15px/1.45 system-ui}
header{background:#112e47;color:white;padding:32px;border-radius:18px}b{color:#74e1ce;letter-spacing:3px}
h1{font-size:clamp(30px,4vw,46px);margin:12px 0}main{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(310px,100%),1fr));gap:16px}
h2{grid-column:1/-1;margin:20px 0 0}h3{margin:10px 0;font-size:19px}article{background:white;padding:22px;border-radius:14px;border:1px solid #d5e1eb;display:flex;flex-direction:column}
article:hover{border-color:#0d817c}a{color:inherit;text-decoration:none}a:hover{text-decoration:underline}p{margin:0 0 18px;color:#49627b}
strong{margin-top:auto}small,footer{color:#046c66;font-weight:600}footer{margin-top:18px;font-size:14px}footer a{margin-right:12px}
</style><header><b>OPENEMLAB &nbsp; / &nbsp; 0.9.0</b><h1>Study library</h1>Local engineering preview · Synthetic designs · Select a study title to inspect the results.<br><a style="color:#86e4d1" href="../docs/catalog/coverage.html">Explore vendor feature coverage ↗</a></header>
<main>"""+cards+"""</main><p>Losses are positive dB. Timing budgets are illustrative. No DDR5 compliance claim.</p></html>""",encoding="utf-8")


if __name__=="__main__":
    for folder,kind,src,*_ in STUDIES:
        run(arguments(command(folder,kind,src)))
    dashboard()
