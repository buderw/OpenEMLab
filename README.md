# OpenEMLab

OpenEMLab is an open-source PCB simulation workbench for signal integrity,
power delivery and thermal analysis. Run a study from the command line or
edit its inputs in a local browser. Each study writes its results to disk
so you can inspect the assumptions and repeat the calculation.

**0.9.0 · Engineering preview** · [Apache 2.0](LICENSE) · [Roadmap](docs/ROADMAP.md) · [Feature coverage](docs/catalog/README.md) · [Build plan](BUILD_PLAN.md)

See the [coupled studies guide](docs/COUPLED_STUDIES.md) for multi-board DC, regulator impedance, weave skew, memory timing, waveform regression, wave-port convergence, enclosure cooling and assembly warpage.

The [field and receiver guide](docs/FIELD_SYSTEMS.md) covers cavity modes, RLC sheets, broadband plane impedance, board-to-die capacitor selection, statistical receivers and 3D creeping-flow cooling.

### PCB extraction and validation

See the [SI-1 acceptance criteria and scorecard](docs/ACCEPTANCE.md) for numerical convergence, measured coupon comparisons and LPDDR5 export checks. Production qualification is still open.
See the [six-layer SMA comparison and measured filter boards](docs/VNA_CANDIDATES.md) for reproducible VNA benchmarks.
The [experiment history](docs/HISTORY.md) records PCB comparisons, mesh passes and controlled material and port studies.

The [catalog](docs/catalog/README.md) counts workflows with partial support separately from tested scope. This includes optional adapters exercised only against offline test doubles. Use the evidence beside each row when deciding whether it fits a production project.

| Task | Guides |
|---|---|
| Import and inspect layouts | [Allegro and AEDB](docs/EDBBRIDGE.md), [PADS routes](docs/PADS.md), [IC power stripes](docs/DEFGRID.md), [shared schematic and routing](docs/CODESIGN.md) |
| Analyze a channel | [Multiport to AMI](docs/AMI.md), [link margin and USB-C screens](docs/LINKMARGIN.md), [IBIS package export](docs/IBISPKG.md) |
| Solve fields | [Parallel-plate waves](docs/PLANARWAVE.md), [touch cells](docs/TOUCHCELL.md), [multipole capacitance](docs/MULTIPOLE.md), [particle transport](docs/PARTICLE.md) |
| Evaluate heat flow | [Prismatic package mesh](docs/PRISM.md), [STEP and IGES](docs/MCAD.md), [thermal component reduction](docs/THERMALBLOCK.md) |
| Optional execution | [CUDA](docs/CUDA.md), [HSPICE](docs/HSPICE.md), [AWS Batch](docs/CLOUDBATCH.md), [PyPIM](docs/INSTANCES.md) |
| Optional Python adapters | [Granta MI](docs/GRANTA.md), [Sherlock](docs/SHERLOCK.md), [RedHawk-SC](docs/REDHAWK.md) |

The standard demo uses CPU solvers. The mechanical CAD demo needs Gmsh 4.15.2 and its runtime libraries. GPU checks require the separate [CUDA dependencies](requirements-cuda.txt).

### Study guides

| Area | Studies |
|---|---|
| PCB and package | [Power layout repairs](docs/PDNEDIT.md), [package back-annotation](docs/PACKAGE3D.md), [rigid-flex bending](docs/FLEX.md) |
| RF and signal integrity | [Foil roughness](docs/FOIL.md), [microstrip filter synthesis](docs/PLANARFILTER.md), [scattering](docs/SCATTER.md), [moving radio links](docs/RFSCENE.md) |
| Thermal and power | [Assembly conduction](docs/ASSEMBLY3D.md), [thermal PID control](docs/HEATCONTROL.md), [charging](docs/CHARGING.md), [power-tree faults](docs/POWERFAULT.md), [motor transients](docs/ELECTROMOTOR.md) |
| Automation and reuse | [Linked models and Python extensions](docs/WORKFLOW.md), [shared job queue](docs/JOBQUEUE.md), [reduced RC models](docs/ROM.md) |

Check [fabrication rules](docs/FABCHECK.md), simulate [regulator feedback](docs/COSIM.md), analyze [harmonics and sidebands](docs/HARMONIC.md) or model a [periodic dielectric cell](docs/WAVECELL.md).

Import [planar CAD](docs/CADBRIDGE.md), map a [regulator tree](docs/POWERCHAIN.md), compare [busbar returns](docs/BUSBAR.md), check [transformer magnetics](docs/MAGNETICS.md) and estimate [cable emissions and pickup](docs/FIELDWIRE.md).

See the [automation guide](docs/AUTOMATION.md) for constrained searches, layout-triggered channel checks and offline result comparisons. The new studies also cover [board edits](docs/BOARDEDIT.md), [stack planning](docs/BUILDUP.md), [cable coupling](docs/CABLE.md), [RF arrays](docs/RFARRAY.md), [shock and vibration](docs/VIBRATION.md) and [thermal bow](docs/THERMOBOW.md).

The demo library uses synthetic boards and device models. Two optional
[measured PCB benchmarks](docs/HARDWARE.md) compare propagation and
stepped-line scattering with published VNA data. Use these results for
exploration and cross-checks. Production launches and connector models
still require independent validation.

## Compare with measured boards

Run `python -m benchmarks.mtrl` for a calibrated FR-4 stepped microstrip
or `python -m benchmarks.backplane` for differential backplane measurements.
The first run downloads files from the publishers. Open `runs/mtrl/report.html`
or `runs/twoline/report.html` to review errors and assumptions. Both analyses
also accept local inputs through the `mtrl` and `twoline` CLI commands.

Run `python -m benchmarks.alignment` to check calibrated propagation
above the original frequency band and export a reusable pair model.
The [calibration guide](docs/HARDWARE.md#checking-calibration-on-other-frequencies)
separates the measured channel delay adjustment from the field prediction.

## Check the field solver

The 0.9 preview adds [frequency-dependent vector port profiles](docs/VECTOR_PORTS.md),
[local tetrahedral refinement](docs/LOCAL_MESH.md) and
[reduced frequency sweeps](docs/ADAPTIVE.md#reusing-field-solutions).
These are opt-in. Try the [eight-pair wave port example](examples/hybrid_wave.json)
with `python -m emlab osfp examples/hybrid_wave.json -o runs/hybrid_wave`.
Only the local tetrahedral option needs the separate Gmsh package.

Use [IPC-2581C or Gerber X2 with Excellon drills](docs/VIA_IMPORT.md) to
inspect imported barrels and model stacked, filled and tapered vias.
Start with `python -m emlab.boardflow examples/gerber_vias.json -o runs/vias`.

Try [shared return planes across two via banks](docs/SHARED_RETURNS.md) with
`python -m emlab.boardflow examples/boardflow_return_bank.json -o runs/return_bank`.
Compare `channel.s8p` and `uncoupled.s8p` using the accompanying `plane_impact.csv`.

Try the [board-to-channel workflow](docs/BOARDFLOW.md) with
`python -m emlab.boardflow examples/boardflow_ipc.json -o runs/bend`.
It traces routed pairs, builds local 3D windows and exports the cascaded Touchstone network.

The [cutout guide](docs/PORTS.md) covers two-plane stripline feeds,
first-order radiation boundaries, [via lands and backdrills](docs/PADSTACKS.md),
[finite foil with face and edge loss](docs/FOIL_LOSS.md), [shielded stack reduction](docs/SHIELD.md) and
[adaptive sampling](docs/ADAPTIVE.md). Run `python -m benchmarks.ports`
to compare a synthetic straight line against a separate cross-section
calculation. Open `runs/port_benchmark/report.html` to inspect complex errors.
The [refined port example](examples/port_refined.json) estimates the effect
of finer transverse meshes on terminal impedance without growing the 3D mesh.
For data lines, strobes and clocks, run a [mixed bus extraction](docs/BUS.md).
Run the [whole-board LPDDR5 screening study](docs/LPDDR5.md#screen-the-entire-board-in-one-command)
or compare [open meanders with VNA data](docs/MEANDERS.md).
The [LPDDR5 read-strobe benchmark](docs/LPDDR5.md) compares one routed
3D window with three cascaded sections from a released KiCad layout.
The [3D CUDA backend](docs/CUDA.md) can factor a local via window once per
frequency and solve all port drives together.

Use [variable-count channels](docs/CHANNELS.md) to export a full 4N-port network
and its 2N-port differential block for N pairs.
For a 32-port example, run [eight-pair via convergence](docs/HYBRID.md#eight-pair-via-convergence)
to check local refinement and crosstalk from both ends before accepting
the cascaded channel.

For one differential pair, [local via convergence](docs/HYBRID.md#local-via-convergence)
checks successive barrel refinements and compares straight lead sections
with 3D cutouts. Run the full-window comparison separately to check the joins.

The [hybrid planner](docs/HYBRID.md) checks copper continuity and return
coverage before solving. The [hybrid example](examples/hybrid.json) combines uniform eight-pair
sections with a local full-wave via transition.

For a single differential pair, run the [automatic hybrid workflow](docs/HYBRID.md#one-differential-pair-and-automatic-window-placement)
with `python -m emlab autopair examples/autopair.json -o runs/autopair`.
The report maps uniform lines and local Maxwell windows onto the routed copper.

## From Cadence to a simulation

Open the [layout explorer](docs/LAYOUT.md) to inspect copper, select pins and
differential pairs, and draw a 3D extraction window. The [Cadence guide](docs/ALLEGRO.md)
covers the KiCad 10 conversion route for Allegro `.brd` and an experimental
SKILL route exporter. OpenEMLab has no native Allegro binary reader.

The [IPC-2581C importer](docs/IPC.md) handles explicit pads, pins, vias and
drill spans within its documented subset. [ODB++](docs/ODB.md) import covers
planar jobs with supplied stack data, including circular traces.
See the [board systems guide](docs/BOARD_SYSTEMS.md) for Gerber X2 artwork, mixed-source board heating, on-die RC, burst scheduling, serial profiles and edge refinement. Start with a coupon and verify
the converted geometry against your source layout. Production Allegro data
has yet to be validated. [Optional PDF export](docs/LAYOUT.md#pdf-reports)
prints a study headlessly.

Try [IPC-2581 electrothermal analysis](docs/IPC.md#one-step-board-studies)
with `python -m emlab solid examples/ipc_heat.json -o runs/ipc_heat`.
This imports a synthetic connector board and solves supply and return
voltage drop with temperature-dependent copper resistivity. The
[connectivity inventory](docs/LAYOUT.md#connectivity-and-physical-quantities)
records copper groups, terminals, barrels and per-layer quantities.

[Board temperature studies](docs/THERMAL.md) include dielectric conduction,
plated vias and component power. Run `python -m emlab solid examples/laminate.json -o runs/laminate`
for electrical feedback or `python -m emlab solid examples/component_heat.json -o runs/component_heat`
for a thermal-only transient.

For [junctions, shared heatsinks and local cooling maps](docs/ASSEMBLY_HEAT.md),
run `python -m emlab solid examples/assembly_heat.json -o runs/assembly_heat`.
Compare the fixed-resistance, plate-fin and liquid cooling models with
`python -m benchmarks.assembly_cooling`.

## Quick start on Windows

Use Git, PowerShell and Python 3.14. The [dependency versions](requirements.txt)
were tested on Windows. From a directory where you keep projects, run

```powershell
git clone https://github.com/buderw/OpenEMLab.git
Set-Location OpenEMLab
python -m venv .venv
$python = ".\.venv\Scripts\python.exe"
& $python -m pip install -r requirements.txt
& $python -m emlab osfp examples/osfp.json -o runs/check-eight
```

Open `runs/check-eight/report.html` locally. The example sends eight
differential pairs through 45 mm of parallel PCB traces and a **synthetic
connector**. At 53.125 GBd, the worst lane should show about 3.62 dB
insertion loss at 26.5625 GHz. This checks that your installation works.

### Compare a real eight-pair channel

Start with the [OSFP guide](docs/OSFP.md) and [example JSON](examples/osfp.json).
Use your own board and connector data. The [KiCad extractor](docs/ROUTEBANK.md)
and [coupled solver](docs/BUNDLE.md) handle straight, uniform traces with
a meshed transverse cross-section. Supply characterized multiport models
for the breakout, launches and connector. Verify the pin map and reference
planes before comparing against an independent full-channel Touchstone export.

The report covers insertion loss, return loss at both ends, crosstalk, mode
conversion and group delay. The output folder includes a 32-port network,
eight individual four-port files and CSV results for all 56 ordered
aggressor and victim combinations.

## Local workbench and examples

From the repository root, generate the offline study library once before
starting the workbench. Some presets depend on outputs from earlier studies.

```powershell
.\.venv\Scripts\python.exe -m emlab.demo
.\.venv\Scripts\python.exe -m emlab.workbench
```

Open `runs/index.html` for offline reports or visit
[127.0.0.1:8765](http://127.0.0.1:8765/) to edit and run studies. Stop the
server with Ctrl+C. It accepts loopback connections and runs one job at a
time. Use trusted inputs. The workbench accepts requests up to 32 MiB.
For larger datasets use project-relative paths under `runs/` or the CLI.

Git ignores `runs/`. Keep private input files and results in separate
job folders there. Regenerating the library overwrites named demo outputs.
Review files before sharing reports, which can include input paths and
model details.

Search the library with **/**, filter by engineering area or star frequently
used studies in this browser. **Recent runs** reopens up to 100 completed
jobs saved by this version. Open **Files** to download reports and data.

For a channel review, start with the [IPC padstack example](docs/IPC.md#internal-via-clearances)
and check land retention and plane voids. Run [3D port convergence](docs/PORTSTUDY.md)
and **Via edge refinement** to check numerical sensitivity. Use
[Measurement correlation](docs/CORRELATION.md) to compare independently
obtained Touchstone files. The bundled references are synthetic. The coarse via
examples expose convergence failures. Search for **Anchored via convergence**
to repeat the test on finer grids. **Via volume convergence** also varies
the dielectric subdivisions. **Automatic via refinement** alternates these
steps and stops when a consecutive set of checks passes or a budget is
reached. These larger studies are opt-in and may take
several minutes. See the [measured backplane holdout](docs/FIELD_HOLDOUT.md)
for a separate comparison with published hardware.

## Choose a study

| Workflow | Start here |
|---|---|
| Differential channels | [Pair geometry and roughness](docs/PAIR.md), [channel checks](docs/CHANNEL_CHECKS.md), [Touchstone](docs/TOUCHSTONE.md) |
| PCB and DC | [KiCad input](docs/BOARD.md), [DC voltage drop](docs/DC.md), [3D conduction](docs/SOLID.md), [power distribution](docs/PDN.md) |
| Field solvers | [Full-wave validation](docs/WAVE.md), [routed cutouts](docs/CUTOUT.md), [stackup extraction](docs/STACKUP.md) |
| Timing and temperature | [Timing analysis](docs/TIMING.md), [copper heating](docs/THERMAL.md), [coupled RF and thermal studies](docs/COUPLING.md) |
| System studies | [Power-aware timing](docs/POWERAWARE.md), [package extraction](docs/PACKAGE.md), [filter design](docs/FILTERS.md) |
| DDR and device behavior | [Rank timing](docs/MEMORY.md), [statistical eyes](docs/EYE.md), [IBIS and equalization](docs/BUFFERS.md) |
| Channel verification | [Vector fitting and passivity](docs/MACROMODEL.md), [variant overlays, tolerance sweeps and conditioning](docs/EXPERIMENTS.md) |
| Stack and layout | [Debye and table models](docs/MATERIALS.md), [IPC-2581C subset](docs/IPC.md), [routing rules](docs/RULES.md), [schematic checks](docs/SCHEMATIC.md) |
| Power integrity | [Distributed plane impedance](docs/PLANES.md), [multi-rail DC and sensing](docs/RAILS.md), [linear and diode circuits](docs/CIRCUIT.md) |
| Cooling and reliability | [Thermal networks](docs/HEATNET.md), [fan and liquid loops](docs/COOLING.md), [mission profiles](docs/RELIABILITY.md) |
| Time-domain fields | [Layered shielding](docs/FDTD.md) |

The library contains deliberately failing cases. In particular, inspect the rank 1 write-leveling margin, the stressed I/O voltage and the second eye mask. The domain-specific guides describe the analytical checks, supported input subsets and missing physics. All supplied boards, part models and loading conditions are illustrative.

## Command line

Use distinct output directories to retain past results. Reusing one replaces same-named outputs. The demo command rebuilds the named sample folders.

```powershell
$python = ".\.venv\Scripts\python.exe"
& $python -m emlab.demo
& $python -m emlab cutout examples/transition.json --rate 6400 -o runs/transition
& $python -m emlab solid examples/thermal.json -o runs/thermal
& $python -m emlab pair examples/synthesis.json --rate 6400 -o runs/synthesis
& $python -m emlab pair examples/materials.json --rate 6400 -o runs/foil
& $python -m emlab route examples/stackup.json --rate 6400 -o runs/stack
& $python -m emlab solid examples/all_copper.json -o runs/geometry
& $python -m emlab solid examples/solid_vias.json -o runs/volume
& $python -m emlab pair3d examples/layered3d.json --rate 6400 -o runs/stripline
& $python -m emlab pair examples/pair_wideband.json --rate 6400 --tdr-ps 80 -o runs/my_pair
& $python -m emlab network runs/my_pair/channel.s4p --order 1 2 3 4 --mask examples/mask.json --rate 6400 -o runs/check
& $python -m emlab cascade examples/cascade.json --rate 6400 --tdr-ps 80 -o runs/channel
& $python -m emlab route examples/board_pair.json --rate 6400 -o runs/layout
& $python -m emlab board examples/board_vias.json --fields -o runs/load
& $python -m emlab pdn examples/pdn.json -o runs/power
& $python -m emlab audit examples/audit.json -o runs/lengths
& $python -m emlab timing runs/lengths/timing.json -o runs/layout_eye
& $python -m emlab timing examples/lane.json -o runs/lane
& $python -m emlab wave examples/wave.json -o runs/tem
& $python -m emlab pair3d examples/pair3d.json --rate 6400 -o runs/coupon
```

The solver uses SI units internally. Input suffixes specify units. For network studies, Sdd21 is forward differential transmission, Sdd11 and Sdd22 are near and far reflection, and Scd21 is forward differential-to-common conversion. S magnitudes use 20 log10 with a −300 dB display floor. Positive insertion and return losses use the opposite sign. An ideal zero shown at the floor carries no measurement precision. Group delay follows the derivative of unwrapped phase. Resolve fast changes with finer sweeps.

For four-port studies, use --max-il and --min-rl for constant dB limits or --mask for a piecewise linear mask covering the sweep. The [example mask](examples/mask.json) is illustrative. Comparison uses forward insertion and both ends of return loss. The check includes mask corners and sample frequencies with dB interpolation. A narrow resonance between samples can still be missed. --rate sets the Nyquist readout in MT/s. --z0 renormalizes a measured network to an equal real single-ended impedance.

## Verify the installation

Run the test suite and benchmarks from the repository root. The optional
Node.js check exercises the generated reports after `emlab.demo` has run.

```powershell
.\.venv\Scripts\python.exe -m pytest -q
.\.venv\Scripts\python.exe -m benchmarks.compare
node tests/check_reports.cjs
```

When reporting an issue, include the software version, command, expected
result and a minimal example you have permission to publish. Remove
customer data, private paths and proprietary models first.

## License

OpenEMLab's original code, documentation and examples are licensed under
the [Apache License, Version 2.0](LICENSE). Third-party dependencies and
external reference materials retain their respective licenses.
