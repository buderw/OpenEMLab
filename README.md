# OpenEMLab 0.6.0 · Engineering preview

[Open the offline study library](runs/index.html) · [Build plan](BUILD_PLAN.md) · [Differential SI](docs/PAIR.md) · [KiCad](docs/BOARD.md) · [DC](docs/DC.md) · [PDN](docs/PDN.md) · [Timing](docs/TIMING.md) · [3D validation](docs/WAVE.md)

This prototype runs on local files. The study library contains synthetic examples with plots, downloadable data and recorded assumptions. Start with [the cascaded channel](runs/cascade/report.html), [sampling before adjustment](runs/timing/report.html) and [sampling after adjustment](runs/trained/report.html). Move across the plots to probe the data.

## Eight pairs to an OSFP connector in 0.6.0

[Run the comparison](docs/OSFP.md) · [Synthetic report](runs/osfp/report.html) · [Agent instructions](AGENTS.md)

Run `python -m emlab osfp examples/osfp.json -o runs/check-eight` from the project root.
The example combines [coupled KiCad traces](docs/ROUTEBANK.md) with a synthetic connector.
For a hardware study supply the actual connector network and port map. The [quasi-TEM
solver](docs/BUNDLE.md) meshes uniform transverse sections. Use characterized multiport
sections for breakouts, vias and launches. Supply an independent full-channel Touchstone
reference to compare all eight lanes and 56 ordered crosstalk paths.

## New in 0.5.1

The [coupled studies](docs/COUPLING.md) transfer full-wave surface and dielectric losses to thermal nodes and link DC rail voltage to package temperatures over time. See the [RF feedback report](runs/rfheat/report.html) and [transient mission](runs/mission/report.html).

* [Power-aware timing](docs/POWERAWARE.md) compares eight data paths under quiet and simultaneous switching loads.
* [Thermal package extraction](docs/PACKAGE.md) derives a compact network from stack geometry and local metal coverage.
* [Filters and matching](docs/FILTERS.md) synthesizes and checks analog, sampled and digital networks.

## New in 0.5

[Study library](runs/index.html) · [Coverage explorer](docs/catalog/coverage.html) · [Roadmap](docs/ROADMAP.md)

| Workflow | Start here |
|---|---|
| DDR and device behavior | [Rank timing](docs/MEMORY.md), [statistical eyes](docs/EYE.md), [IBIS and equalization](docs/BUFFERS.md) |
| Channel verification | [Vector fitting and passivity](docs/MACROMODEL.md), [variant overlays, tolerance sweeps and conditioning](docs/EXPERIMENTS.md) |
| Stack and layout | [Debye and table models](docs/MATERIALS.md), [IPC-2581C subset](docs/IPC.md), [routing rules](docs/RULES.md), [schematic checks](docs/SCHEMATIC.md) |
| Power integrity | [Distributed plane impedance](docs/PLANES.md), [multi-rail DC and sensing](docs/RAILS.md), [linear and diode circuits](docs/CIRCUIT.md) |
| Cooling and reliability | [Thermal networks](docs/HEATNET.md), [fan and liquid loops](docs/COOLING.md), [mission profiles](docs/RELIABILITY.md) |
| Time-domain fields | [Layered shielding](docs/FDTD.md) |

The library contains deliberately failing cases. In particular, inspect the rank 1 write-leveling margin, the stressed I/O voltage and the second eye mask. The domain-specific guides describe the analytical checks, supported input subsets and missing physics. All supplied boards, part models and loading conditions are illustrative.

## Earlier studies

| Study | What to inspect |
|---|---|
| [Routed copper loss](runs/rough_transition/report.html) | Compare smooth and rough copper through bends and vias with [first-order loss estimates](docs/CUTOUT.md). |
| [Mesh comparison](runs/compare/report.html) and [automatic refinement](runs/refine/report.html) | Check which settings move the result. The example misses the reflection target. |
| [Eight-port import](runs/multiport/report.html) and [fixture removal](runs/deembed/report.html) | Extract four ports, renormalize and remove characterized launches. See [channel checks](docs/CHANNEL_CHECKS.md). |
| [Quantized timing](runs/training/report.html) | Tune the strobe and individual data delays. The timing budget is illustrative. |
| [Temperature feedback](runs/feedback/report.html) | Inspect how the resistivity and voltage drop change as copper heats. |
| [Capacitor selection](runs/decaps/report.html) | Compare [all legal populations](runs/decaps/populations.csv) by price and worst impedance relative to target. |

## Studies and coverage

[Feature comparison](docs/catalog/README.md) · [Interactive comparison](docs/catalog/coverage.html) · [CSV crosswalk](docs/catalog/coverage.csv) · [Priorities and acceptance criteria](docs/ROADMAP.md)

* [Routed cutout](runs/transition/report.html) solves a small KiCad pair with bends, a common plane opening and two via barrels. [The reference case](runs/cutout/report.html) uses a straight section. Both produce a field sample in VTU format and four-port Touchstone data. Read the [model limits](docs/CUTOUT.md) before interpreting them.
* [Width synthesis](runs/synthesis/report.html) selects a nominal width for a requested differential impedance. Edit the target and manufacturing bounds under `synthesize` in the [example](examples/synthesis.json). The edge gap remains fixed. The numerical search tolerance is 0.05 Ω. Recheck the rounded manufacturing width on a refined mesh.
* [Copper heating](runs/thermal/report.html) transfers DC loss to a thermal solve on the same tetrahedra. The [thermal model](docs/THERMAL.md) calculates a steady field and optional transient peaks under constant electrical load.
* Four-port studies also export `matrices.csv` with complex S, Z and Y in the selected single-ended port order. A blank matrix at a singular frequency is counted in the summary. AC PDN targets may be constant or a mask as described in [PDN](docs/PDN.md).

## Copper and dielectric studies

The repository contains the source and synthetic fixtures. Run the installation steps below on a new checkout to generate the linked local reports. The preview archive includes the reports.

| Study | Scope |
|---|---|
| [Rough versus smooth copper](runs/materials/report.html) | Compare insertion loss, return loss and delay for identical geometry, with per-ply Dk and Df. See [material models](docs/MATERIALS.md). |
| [KiCad stackup](runs/stackup/report.html) and [coating](runs/mask/report.html) | Extract multiple dielectric plies and optional planar solder mask. See [stackup import](docs/STACKUP.md). |
| [All named copper](runs/copper/report.html) | Rotate the mesh and isolate copper regions. The inventory lists modeled and excluded nets. |
| [3D DC](runs/solid/report.html) | Solve current through solid copper and plated barrels. Download the tetrahedral VTU mesh for sectioning. See [solid conduction](docs/SOLID.md). |
| [3D stripline](runs/layered3d/report.html) | Four-port coupon with layered dielectrics and finite-thickness conductor surfaces. See [full-wave limitations](docs/WAVE.md). |

Volumetric DC and full-wave simulations use different meshes. The layered pair solver includes surface losses. The routed solver meshes sheets and via walls in a rectangular KiCad region and optionally estimates conductor loss from the solved magnetic field. It does not run arbitrary imported PCB solids through a full-wave solve.

## Run the local workbench

From PowerShell on this workstation, run the following when convenient.

```powershell
Set-Location F:\Sims\OpenEMLab
.venv\Scripts\python.exe -m emlab.workbench
```

Visit [the loopback address](http://127.0.0.1:8765/) in a browser. The command itself opens no browser. Stop the server with Ctrl+C. Only loopback connections are accepted. Run one study at a time. The workbench stores inputs and results under runs/jobs with a new directory per run. Use trusted inputs. The HTTP request limit is 32 MiB. The CLI supports larger input files subject to available resources.

* Select **Imported four-port network** for a measured or simulated [single-ended Touchstone file](docs/TOUCHSTONE.md). Map near positive, near negative, far positive, far negative. For a file ordered P-in, P-out, N-in, N-out, enter 1 3 2 4. Verify polarity against the fixture.
* Select **Uniform differential pair** for coupled microstrip. Adjust geometry, dielectric, frequency and loss settings. The report includes odd and even potential maps and a mesh overlay.
* Select **KiCad differential pair** for straight, aligned runs with continuous plane coverage. Select **Bends and via transition** for experimental 3D cutouts. Edit the JSON net names, port layers, window and sweep to fit the board.
* Select **Skew and impedance change** to cascade uniform line models, measured sections and independent delays. JSON file paths are relative to the project directory. Web input references must be under examples or runs. The CLI accepts other local paths.
* Select **Eight-bit sampling window** to explore sampling phase, training, thresholds and setup/hold budgets. The example depends on runs/strobe/channel.s4p. Generate the study library first on a fresh installation.

## Command line

Use distinct output directories to retain past results. Reusing one replaces same-named outputs. The demo command rebuilds the named sample folders.

```powershell
$python = ".venv\Scripts\python.exe"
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

**Limits.** Use --max-il and --min-rl for constant dB limits or --mask for a piecewise linear mask covering the sweep. The [example mask](examples/mask.json) is illustrative. Comparison uses forward insertion and both ends of return loss. The check includes mask corners and sample frequencies with dB interpolation. A narrow resonance between samples can still be missed. --rate sets the Nyquist readout in MT/s. --z0 renormalizes a measured network to an equal real single-ended impedance.

## Reproduce on another machine

The supplied requirements pin the tested Python 3.14 Windows environment. On a clean copy, create the virtual environment and regenerate examples.

```powershell
python -m venv .venv
.venv\Scripts\python.exe -m pip install -r requirements.txt
.venv\Scripts\python.exe -m pytest -q
.venv\Scripts\python.exe -m emlab.demo
.venv\Scripts\python.exe -m benchmarks.compare
node tests/check_reports.cjs
```

The last optional step uses Node.js to check dashboard links, report scripts and plot interactions with a mock canvas. The heavy numerical CLI kernels default to one BLAS/OpenMP thread. The 3D comparison is a separate sensitivity study. The current build has no Palace, openEMS, ngspice or PyPEEC runtime dependency.

## Boundaries

This is an engineering preview evaluated against synthetic fixtures and analytic checks. No physical coupon, VNA, vendor simulator, IBIS model or DDR5 compliance suite has been used. No TI files are included. The working name and proposed Apache 2.0 license remain provisional. No license has been granted for redistribution of the original project yet. Dependencies retain their own licenses.
