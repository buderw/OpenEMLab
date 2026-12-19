# Coupled studies and regression checks

Run from the repository root with the environment activated. All supplied cases use synthetic examples. The demo command creates the strobe network needed by the memory study, generates the reports and updates the local study library. It does not launch a browser.

```powershell
python -m emlab.demo
```

Open `runs/index.html` to review the studies. Each report has a corresponding `summary.json`. To repeat individual studies, run the matching command below.

```powershell
python -m emlab powergrid examples/powergrid.json -o runs/powergrid
python -m emlab pdn examples/regulator.json -o runs/regulator
python -m emlab weave examples/weave.json -o runs/weave
python -m emlab memorycheck examples/memorycheck.json -o runs/memorycheck
python -m emlab scope examples/scope.json -o runs/scope
python -m emlab compare examples/wavecheck.json -o runs/wavecheck
python -m emlab enclosure examples/enclosure.json -o runs/enclosure
python -m emlab warpage examples/warpage.json -o runs/warpage
```

## Power delivery

**Multi-board DC** reduces each KiCad sheet mesh to a terminal conductance matrix by eliminating internal nodes. Select pins in each block and reference them as `Block.Ref.Pin`. Links are resistors. Provide one source with positive series resistance and fixed current loads between the two rails. All selected pins must connect to one of the rails. The source limit scales all requests proportionally and reports the served fraction. This is a demand allocation rule. Real converters may fold back, shut down or lose regulation.

* `resistance_ohm` gives two-terminal resistance with source and loads disconnected. Entries across isolated rails are null.
* `transfer_ohm` maps load current increments to voltage drops in load order with the source resistance included, before applying demand scaling.
* `assembly.cir` contains the passive DC subcircuit. Pins p0, p1 and so on follow `terminal_order`. Add the source and loads separately. Recheck with a finer mesh before using extracted values.

**Regulator and capacitor data** combines a small-signal VRM with capacitor placement search. For angular frequency ω and s = jω, output impedance is Rload + ΔR s/(s + 2πfc) + sLphase/N. The first two resistance parameters describe the entire output. Only the phase inductance scales with phase count. The model excludes switching ripple and feedback instability.

Supply component CSV columns `frequency_Hz,real_ohm,imag_ohm`. Use increasing frequencies covering the sweep and nonnegative resistance. The frequency solver interpolates real and imaginary parts against log frequency. Coarse sampling can hide resonances. Frequency tables do not establish time-domain causality. Check sampled mask failures even when the optimizer returns a preferred population.

## Routing, memory and waveforms

**Weave** integrates time of flight through parallel periodic yarn and resin bands at the two trace centers. Angle zero runs along the bands. Supply effective path permittivities from a suitable cross section. The best angle minimizes worst absolute skew over sampled lateral offsets. Repeat with finer offsets and include board angle tolerance. The model omits transverse yarns and trace-width averaging.

**Memory check** matches command, read and write signals by rank and lane across planned paths and routed channels. Both use the same timing settings. The switching example drives a separate shared PDN with illustrative patterns. The sum of peak TX droop and absolute ground shift in volts times `relative_delay_ps_per_V` gives an extra setup and hold uncertainty for a third timing run. Set this sensitivity from characterized relative data and clock delays. The peaks may occur at different times. Leveling uses nominal crossings. Inspect the switching failures and individual group results before drawing conclusions about training. These are timing screens without DDR protocol certification.

**Scope** requires CSV files with increasing `time_ps` and named columns sharing units. Candidates must span the reference interval. The solver compares piecewise-linear traces at the union of knots and integrates squared error over time. Each absolute limit applies to peak error. No time shift or amplitude normalization is fitted.

**TDR** summaries now rank up to 20 edges at each end by the impedance change over approximately one rise time. The threshold is 1% of differential reference impedance. The reported times are round trips. Echoes, finite bandwidth and the time window can alter the detected peaks.

## Field convergence

**Wave check** runs successive XY refinements then holds the final mesh settings fixed while increasing the transverse wave profile refinement. Set `auto_refine.wave_steps` to 2 or 3 and begin with wave ports at level zero. The [local edge study](BOARD_SYSTEMS.md) supports up to 7 levels and a final cross-check. Inspect `progress.html` during a run or read `progress.json` after each solve. Each stage needs two consecutive comparisons inside insertion, reflection and phase limits. The XY test requires increasing free-edge counts and the port test requires constant counts. The two tests are sequential. Cross-check the final port level on a finer volume when the results are sensitive. Stability alone cannot validate a port or establish agreement with measurements.

## Thermal and mechanical screens

**Enclosure** couples an insulated-edge conducting plate to one prescribed air stream per row. Cells are numbered from zero at the inlet and flow follows increasing x. Each air cell uses its outlet temperature for heat exchange. Enter total effective film coefficient per plan area, mass flow in g/s per row and heater powers in watts. An optional movable heater is evaluated at each allowed cell to minimize peak plate temperature. The threshold splits outlet mass flow and measures hot plate area. Flow redistribution, fan pressure and 3D recirculation require additional modeling.

**Warpage** uses a small-deflection, equibiaxial free plate. Layers are added bottom to top. The existing stack first equilibrates at the step temperature, then each new full-area layer bonds stress-free in that shape. The solver balances force and moment with biaxial modulus E/(1−ν). Positive curvature indicates increasing strain toward the top. Corner bow is relative to the plate center. This model omits fixtures, local components, creep, cure shrinkage and spatial temperature gradients.
