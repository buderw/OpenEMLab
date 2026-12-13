# KiCad studies

Run these commands in PowerShell from the OpenEMLab directory. The board path in a study is relative to the working directory. Each command writes its own files without opening a viewer. Inspect the generated report.html when convenient.

```powershell
.venv\Scripts\python.exe -m emlab route examples/board_pair.json --rate 6400 -o runs/route
.venv\Scripts\python.exe -m emlab board examples/board_loop.json --fields -o runs/board-loop
.venv\Scripts\python.exe -m emlab board examples/board_vias.json --fields -o runs/board-vias
.venv\Scripts\python.exe -m emlab audit examples/audit.json -o runs/audit
.venv\Scripts\python.exe -m emlab timing runs/audit/timing.json -o runs/audit-timing
.venv\Scripts\python.exe -m pytest tests/test_board.py tests/test_audit.py -q
```

The examples are synthetic parser and solver fixtures. Only OpenEMLab round trips were tested. Use KiCad's DRC and inspect connectivity, zone fills, net names, drill sizes and stackup before running a real study. File structure follows the [KiCad board format](https://dev-docs.kicad.org/en/file-formats/sexpr-pcb/) and [S-expression reference](https://dev-docs.kicad.org/en/file-formats/sexpr-intro/).

## Differential insertion loss and return loss

Copy [board_pair.json](../examples/board_pair.json) and set `board`, `nets` in positive and negative order, and `reference_net`. The extractor processes collinear segments, even if stored in opposite directions. It checks for one continuous run per conductor, equal lengths, aligned endpoints, equal widths, a common layer and filled return copper. It fits the section between trace centerline ends. The near end has the smaller X coordinate or, for vertical routes, smaller Y. The output order is near+, near−, far+, far−.

* Outer layers become microstrip over the next copper layer. Internal layers become stripline between the neighboring planes. The solver accepts multiple plies and different media and distances on the two sides. See [stackup extraction](STACKUP.md) for material order, surface roughness and planar solder mask.
* The study takes thickness, separation, permittivity and loss tangent from the saved stackup. Use `thickness_mm_by_layer`, `er` and `tan_delta` for explicit material overrides. Missing loss tangent requires an explicit value, including zero for lossless dielectric. Sweep and field parameters follow the [pair solver](PAIR.md).
* Each reference plane must cover the run and an additional three dielectric heights on each side. This is a screening rule. A nearby plane boundary can still affect the fields. The model neglects unrelated copper, launches and finite-plane effects. Outer layers use air above the trace unless `include_mask` is enabled. Avoid this model for coplanar structures. Routed bends, unequal widths, vias, incomplete plane coverage and length mismatch fail extraction. Use measured or simulated four-port files for discontinuities.
* Inspect section.json for dimensions, port coordinates and board hash. The CLI saves channel.s4p, sweep.csv, model.json and summary.json alongside the report. The 6400 MT/s marker is 3.2 GHz. The example 100 mm microstrip produces about 97.91 Ω differential impedance, 0.97 dB insertion loss and 36.7 dB near-end return loss there. These numbers describe the idealized line. They do not establish board accuracy.

## DC drop

Copy [board_loop.json](../examples/board_loop.json) or [board_vias.json](../examples/board_vias.json). Use unique footprint reference and pad-number combinations such as `J1.1` to select source and load terminals. The importer selects nets from these endpoints. The solver checks physical connectivity independently of the net names.

| Input | Meaning |
|---|---|
| `mesh_mm` | Nominal grid pitch before constrained triangulation. Default 0.5 mm. Refine until the quantity of interest is stable. |
| `rho_ohm_m` | Common resistivity for copper sheets and barrels, default 1.724e−8 Ω·m. |
| `thickness_mm_by_layer` | Optional map of copper layer names to thicknesses in mm. Overrides the saved stackup. |
| `z_mm_by_layer` | Optional explicit midplane coordinates increasing from front to back in mm. Supply all crossed layers when overriding the stack. |
| `plating_mm` | Radial barrel plating. Required for plated holes. Drill values are treated as finished bore diameters. |
| `source`, `loads`, `contact_ohm` | Source and load terminals, voltage, currents and optional external contact resistance as in the [DC worker](DC.md). |

Straight and circular arc tracks, circular through or blind vias, rectangular, circular, oval and roundrect pads, and saved filled zones are supported. The importer handles footprint rotation, circular and oval non-plated pad drills and simple round plated holes. Refill and save zones before import. The importer checks for missing fills but cannot detect stale ones. Zone outlines do not substitute for copper. The selected layer and net polygons are merged at 1 nm precision. Overlapping selected nets fail the study. Each sheet is divided into clipped grid cells and triangulated. Terminal SMD pads become equipotential regions. Plated barrel rims are equipotential on each layer and adjacent rims are linked by annular resistances. A plated pad terminal attaches at its first copper layer. The mesh limits are 100,000 nodes overall and 250,000 bounding cells per region.

Unselected nets, their plated holes, graphical copper and Edge.Cuts milling remain outside this model. Use NPTH pads for slots in these fixtures. Avoid boards with features the importer omits. Custom pads, plated slots, nonuniform pad stacks and overlapping terminal groups such as selected via-in-pad contacts are unsupported. Round boundaries use polygon approximations. Review mesh.sheets in summary.json for per-layer area, thickness, island count and field ranges. The board section contains via depths, drilling and plating data.

The 5 A two-strip case produces 0.753714 V at the load. The second case contains two 0.4 mm plated vias, an oval slot and one floating island. The via currents are +5 and −5 A from front to back and the unpowered island warning is intentional.

| Via coupon pitch | Nodes | Load voltage | Total loss |
|---:|---:|---:|---:|
| 0.5 mm | 2,722 | 0.742971 V | 1.285143 W |
| 0.25 mm | 8,234 | 0.742721 V | 1.286394 W |
| 0.125 mm | 29,215 | 0.742582 V | 1.287088 W |

This refinement test measures numerical stability. Only the straight strip has a closed-form reference.

## Byte-lane route and timing audit

Copy [audit.json](../examples/audit.json). Supply `strobe_nets` in positive and negative order, a list of `data_nets`, `rate_mtps` and measured or estimated `ps_per_mm_by_layer`. Optional `ps_per_mm_by_net` overrides layer values on named nets. Use `via_ps_per_mm` when a path changes layer. `package_delay_ps` gives the sum of launching and receiving package delays per net, default zero. User limits `max_dq_skew_ps` and `max_dqs_skew_ps` bound absolute data skew from the strobe mean and absolute mismatch between strobe polarities.

The audit walks one point-to-point endpoint graph per net. It measures straight segments, three-point circular arcs and the vertical distances between used layers on vias. Unused via stub length is recorded separately. Open chains with extra gaps, endpoint branches, loops, missing via landings and signal zones fail. The graph cannot see mid-segment shorts, overlapping track bodies, pad conduction or package topology. Check DRC first.

Arrival time equals the sum of the path lengths multiplied by the supplied propagation constants plus package delay. Data skew subtracts the mean of the two strobe arrivals. Positive skew indicates late arrival. The supplied propagation constants are example assumptions. Calibrate them for the board and section type before interpreting skew. Signal loss, reflections, coupling, via resonances, receiver behavior and training are outside this flight-time estimate.

When the study includes `timing`, the command writes a timing.json for the timing worker. The generated paths contain ideal delays only. A frequency-dependent path may replace an ideal delay, but remove any board delay already included in its transfer function to avoid counting it twice.

The synthetic eight-bit example intentionally includes a late DQ7. Its two via transitions add 3.13 mm vertical travel. At 6400 MT/s its estimated skew is +86.171 ps, or 0.5515 UI. It exceeds the example 40 ps budget and arrives after the nominal half-UI sample. The strobe mismatch is −2 ps. These user limits and example patterns do not establish DDR5 compliance.
