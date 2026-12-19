# Board systems and convergence studies

Run from the repository root with the Python environment activated. All examples use synthetic inputs. The full demo generates the strobe file used by the memory example and builds the study library without opening a browser.

```powershell
python -m emlab.demo
```

To run individual studies, use the following commands.

```powershell
python -m emlab compare examples/edgecheck.json -o runs/edgecheck
python -m emlab gerber examples/gerber.json -o runs/gerber
python -m emlab airflow examples/airflow.json -o runs/airflow
python -m emlab powergrid examples/boardheat.json -o runs/boardheat
python -m emlab diegrid examples/diegrid.json -o runs/diegrid
python -m emlab burst examples/burst.json -o runs/burst
python -m emlab serial examples/serial.json -o runs/serial
```

## Interpreting field convergence

Compare [the coarse control](../examples/wavecheck.json) with [the edge-refined study](../examples/edgecheck.json). Both use the same board window, materials, three frequencies and convergence limits. The new study places transverse cuts on either side of each trace edge. With `local_port_mesh` enabled, the first two transverse subdivisions are uniform. Subsequent levels mark triangles within two local diameters of open PEC tips. Neighboring elements share new edge nodes, and children inherit parent dielectric properties. A 60,000 triangle limit applies per face.

The transverse mesh corrects terminal impedance through an electrostatic energy calculation. The vector eigenmodes still use the original volume face. This check measures sensitivity to terminal scaling. It cannot establish eigenmode accuracy or replace comparison with a calibrated measurement.

Use `auto_refine.cross_check` with `wave_steps` to run the preceding two XY grids again at the final transverse level. The combined flag in `summary.json` requires both cross-checks, two successive XY checks with increasing free-edge counts, and two successive transverse checks at fixed volume size. The comparisons use peak changes in insertion loss, complex reflection and phase. The `outside_targets` count compares every variant to the initial coarse baseline, so a converged sequence can still have a large count. Inspect `progress.html` or `refinement` for successive errors. Extend the frequency grid, check dielectric-axis resolution, and repeat on the actual structure before relying on the results.

## Manufacturing input

[Gerber X2](../examples/gerber.json) requires ordered positive copper files with FileFunction layer numbers and one TO.N net on each dark object. Use leading-zero omission, absolute coordinates, matching X and Y precision, explicit units, and both axes on each operation. Supported artwork includes circular strokes, circular and rectangular flashes, single closed linear regions and clear-polarity subtraction. The converter rechecks the imported copper areas and connectivity.

Supply the rectangular extent in mm, copper thickness and dielectric properties explicitly. Contours preserve copper area while discarding centerline routing semantics. Drill connectivity, component terminals, aperture macros, repeats, arc commands and netless artwork are outside this adapter. Use [IPC-2581C](IPC.md) for boards requiring explicit terminals and vias. The Gerber example uses a subset of the [Ucamco format](https://www.ucamco.com/en/gerber).

[ODB++](ODB.md) now accepts round-ended A traces and OC surface arcs. IPC-2581C accepts PolyStepCurve in board and copper contours. Circular contour edges are sampled to a nominal 0.001 mm chord error. The adapter reverses the Y axis during IPC conversion. See the [ODB++ feature records](https://odbplusplus.com/wp-content/uploads/sites/2/2024/08/odb_spec_user.pdf#page=172) and [IPC polygon attributes](https://www.artwork.com/ipc2581/IPC-2581C.pdf#page=46).

## Power and cooling

**Airflow** solves a pressure network on a rectangular shallow gap. Each face uses the series hydraulic resistance of its two half-cells, with no lateral flow through enclosure edges. The first and last columns connect to ambient. Flow uses laminar parallel-plate resistance and heat transport uses upwind enthalpy with a supplied film coefficient. Enter restrictions as local gap heights. A vertical enclosure adds a buoyancy pressure term proportional to local air temperature rise. Set `pressure_Pa` to zero for passive chimney flow. Inspect mass and energy residuals, peak Reynolds number and warnings. A face index of −1 represents an opening. The model omits turbulence, jets, entrance effects and full 3D momentum.

**Connected boards** accepts KiCad files and inline IPC board objects. The example imports a CSV with headers `cell,current_A` and divides each current over explicitly assigned supply/return pairs in proportion to their weights. The CSV is a neutral interchange format. Each board's terminal conductance is scaled by the reciprocal of its copper resistivity factor. Copper losses enter the cooling plate at user-selected board cells. A relaxed iteration updates the board temperatures until the maximum temperature mismatch falls below 0.00001 °C. One temperature represents all the copper on a board. Link, source and load losses are excluded from the heat input unless separately represented by heaters.

**Die grid** solves two resistive meshes coupled by cell capacitance. Specify horizontal and vertical resistance per segment on each rail. Multiple bumps connect to ideal sources through the specified bump resistances. A DC solution initializes the first sample, followed by backward Euler at each supplied time. Repeat with smaller steps to assess time resolution. The study exports minimum local voltage, bump current, a passive SPICE subcircuit and a standalone circuit with piecewise-linear current stimuli. Pin order follows the bump list. An external simulator can interpolate the stimulus differently. External deck correlation is pending.

## Timing and channel checks

**Burst** adds user-defined command limits to the electrical timing study. The schedule uses integer controller clock cycles. It checks activate spacing and windows, precharge, refresh, column spacing, shared data bus occupancy and rank and direction changes. A uniform register delay applies before data latency. The supplied example deliberately violates two turnaround constraints. Initially all banks are closed. This simplified model excludes bank groups, row addresses, auto-precharge and detailed controller behavior. The electrical solver uses independent periodic patterns. A clean schedule alone cannot demonstrate DDR compliance.

**Serial** evaluates both directions of each selected four-port channel. Order the input as near positive, near negative, far positive and far negative. Raw line rate divided by bits per symbol gives symbol rate. Frequency bounds are multiples of Nyquist. User limits apply to positive insertion loss, positive return loss, signed differential-to-common conversion in dB and peak-to-peak delay. Out-of-band profiles fail explicitly. The supplied PCIe and Ethernet profiles set rates and signaling metadata using the [IEEE Ottawa SI overview](https://r7.ieee.org/ottawa-aps-mtts/wp-content/uploads/sites/63/Signal-Integrity-Power-Integrity-Overview-2024_01-DR1.pdf#page=2). Encoding labels do not invoke a bit encoder. Equalization, receiver behavior and standards compliance require additional analysis.
