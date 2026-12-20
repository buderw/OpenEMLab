# Hybrid route checks

Use the [synthetic eight-pair example](../examples/hybrid.json) as a starting point.
Run it from the repository root with
`python -m emlab osfp examples/hybrid.json -o runs/hybrid`.

## Choosing the planes

Supply eight ordered [P, N] pairs, a separate reference net and
`bounds_mm` in xmin, ymin, xmax, ymax order. The channel runs along increasing X.
Choose either a positive `via_margin_mm` around each signal drill or an ordered
list of disjoint X intervals in `windows_mm`. For the example, replacing the
margin with `"windows_mm": [[1, 3]]` gives the same planes.

Keep three dielectric heights of reference copper beyond each outer trace
edge at each join. Include the full via lands, local returns and all
discontinuities inside the 3D windows. Increase the Y span if a side wall
touches non-reference copper. Only the selected rectangle is modeled.
Reference planes may extend through its side walls. Geometry wholly outside
the rectangle can still affect a physical board.

## What the planner checks

* Each line must have a uniform, ordered bank and continuous adjacent returns.
  Additional copper on other nets or layers and drills in a line interval
  cause rejection. Use a larger window or a dedicated coupon.
* Each window inherits signal and return layers independently from both
  adjoining lines. Explicit `near_layers` and `far_layers` must agree.
  Single-return ports require one reference and split ports require two.
* Before the frequency sweep, the planner checks strip positions and widths
  against the line within the board grid of 1 nm, verifies return coverage,
  and follows connected copper islands through plated lands between faces.
  It repeats these checks on the simplified polygons from the 3D mesher.
  This adds a planar mesh pass per window. If simplification changes a port,
  reduce `curve_tolerance_mm` and place the join farther from the transition.

## Settings and limits

Set shared stackup and dielectric overrides on the hybrid section. Use
`line` for cross-section mesh and loss settings and `window` for 3D controls,
including required positive `mesh_mm` and `air_mm`. Supply frequency and
impedance at channel level. Internal delay removal would shift the physical
join and is rejected. The default window uses PEC while the line includes
copper loss. See [port models](PORTS.md) for conductor and boundary choices.

Connectivity checks cannot establish field convergence or quantify the error
from cascading separate domains. Vary the join locations, side clearances
and mesh densities and compare the resulting S-parameters. The planner
assumes a common parallel bank and does not partition arbitrary routed graphs.

## One differential pair and automatic window placement

Choose **Hybrid pair · detect transitions** in the layout explorer.
Select P, N and a return net. Draw the entire analysis rectangle with
uniform traces crossing both X boundaries. Choose **Prepare study**,
check the port settings, plating and grid, then run. The viewer starts
with PEC windows. Use the [example](../examples/autopair.json) for
perturbative copper loss. Check metal and material settings for both
the line and the window. The defaults do not represent a particular board.

```powershell
python -m emlab autopair examples/autopair.json -o runs/autopair
python -m emlab compare examples/autopair_compare.json -o runs/autopair_compare
```

Choose exactly one of windows_mm, via_margin_mm or feature_margin_mm.
The feature option projects all non-horizontal signal polygon edges and
drills inside the rectangle onto X, adds the requested clearance in mm
and merges overlapping intervals. It works for one pair and for the
eight-pair hybrid planner. Bends, arc approximations, pads, width changes
and drill openings can all trigger windows. Uniform intervals and their
returns must pass the same geometric checks as manually placed joins.
Reference splits can require explicit windows. No transition means the
uniform route solver is appropriate. No room for uniform leads means
the selected bounds or window margin need to change. Arbitrary board
routing and automatic pin-to-pin traversal remain outside this planner.

The single-pair solve cascades full four-port matrices on one frequency
grid. The report projects the signal copper onto its window map. Inspect
route_plan in summary.json and section_inputs in model.json. The example
uses three frequencies to check the joins. It is too sparse for TDR.
The full-window comparison at 4 GHz differs by 0.0076 dB in insertion
loss and 1.20 degrees in phase. The complex reflection difference of
0.0132 exceeds the default 0.01 target. Neither solver is a measured
reference. Check boundary positions and mesh convergence independently.

## Local via convergence

The single-pair [example](../examples/autopair_local.json) finds a bend and
two vias, solves the connected discontinuity with wave ports, and cascades
the resulting four-port between two uniform lines. Select **Hybrid route
with via refinement** in the workbench or run both commands in order.

```sh
python -m emlab autopair examples/autopair_local.json -o runs/autopair_local
python -m emlab compare examples/autopair_local_compare.json -o runs/autopair_local_compare
```

Set via_convergence in the top-level autopair study. Use positive margin_mm
and target_mm as in [local barrel meshing](CUTOUT.md#local-refinement-around-plated-barrels).
Choose 2 to 5 max_passes and at least two required_changes. Set all four
limits. Reflection, transmission and conversion use peak absolute complex
differences over both differential drives. Delay uses the worst change in
interval group delay in ps. Use three or more direct samples with adequate
phase resolution. Fixed window.via_refine and adaptive frequency sweeps
are incompatible with automatic local convergence.

Each window containing barrels starts on the original mesh. The solver
requires increasing free edges, consecutive changes below or equal to
limits, and passing reciprocity and passivity screens. A failed window
stops the cascade. Windows without barrels are solved once. In summary.json
inspect route_plan.sections for the history of each window. The chosen
local settings are also recorded in model.json under section_inputs.
For eight pairs see [bank convergence](#eight-pair-via-convergence).

Optional line_audit_mm checks a centered sample of each uniform section,
capped at its length. The solver compares the original quasi-TEM cross
section with a Maxwell cutout at the same planes and reference impedance.
It inherits the window's port and conductor models, omits the transition
refinement boxes, and uses the actual signal and return layers. These
checks are diagnostic. They leave the channel response unchanged.

In the example, three via refinements increase the local solve from
11,104 to 24,681 free edges. All three changes pass. At 9 GHz the
full-window comparison still misses the default complex reflection
and phase limits (0.02446 and 2.77 degrees). The longer uniform lead
alone differs by 0.01621 in reflection. Local mesh stability cannot
establish agreement between the two models. Check terminal resolution,
dielectric subdivisions, foil treatment and join positions before using
this workflow on a design. Both simulations use synthetic geometry.

### Fixed-mesh diagnostic

Repeat the model comparison with anchored transverse constraints, a
0.06 mm edge offset and two cells per dielectric. This run fixes the
via pass count at three so both models use the same refinement policy.

```sh
python -m emlab autopair examples/autopair_fixed.json -o runs/autopair_fixed
python -m emlab compare examples/autopair_fixed_compare.json -o runs/autopair_fixed_compare
```

| Peak difference over five samples, 2 to 9 GHz | Original grid with local refinement | Fixed finer grid |
|---|---:|---:|
| Insertion loss (dB) | 0.01429 | 0.01302 |
| Complex reflection (linear) | 0.02446 | 0.01055 |
| Transmission phase (degrees) | 2.768 | 0.331 |
| Forward group delay (ps) | 0.890 | 0.101 |

The finer comparison still exceeds the 0.01 reflection limit at 9 GHz.
The fixed case is a diagnostic only. Applying the automatic policy from
autopair_local.json to the finer window fails the three-change rule.
The second local pass changes reflection by 0.02718 and transmission
by 0.02398, above the 0.02 limits. Only the next two changes pass.
The lead audits and full-window comparison measure different effects.
Neither can substitute for a measurement on characterized hardware.

## Eight-pair via convergence

Select **Eight-pair via convergence** in the workbench or run the
[synthetic bank](../examples/hybrid_local.json) from the project root.

```sh
python -m emlab osfp examples/hybrid_local.json -o runs/hybrid_local
```

Set via_convergence on the whole OSFP study. Each extruded cutout containing
a plated barrel is solved first on its base mesh and then on successive
local refinements. Use at least three direct frequency samples. The example
opts into large_mesh for the bank with one frequency worker. Select a
smaller max_free_edges in the window if needed. The existing mesh_check
option is for quasi-TEM studies without cutouts.

The solver drives each of the eight differential lanes from both ends.
Reflection and transmission compare the same lane. NEXT and FEXT compare
the seven other lanes at the driven and opposite ends respectively.
Conversion checks every common-mode output. Limits on these five metrics
are absolute complex wave changes in linear units. Delay uses the largest
absolute change in transmission group delay in ps between adjacent samples.
A small absolute crosstalk change can correspond to a large change in dB
for weak coupling. Inspect the coupling curves separately.

Each via window must pass the configured number of consecutive changes,
including passivity and reciprocity screens. The complete channel is then
compared with a second cascade in which every refined window is replaced
by its preceding mesh. Other sections are held fixed. A failed check
stops the run before it writes a new channel network. Use a fresh output
directory so earlier results cannot be mistaken for the current run.

Inspect via_mesh_check in summary.json for the worst drive, receiver,
end and frequency per metric. Section details retain the mesh history
and selected settings. The acceptance table covers the final cascade.
For the synthetic 1, 2 and 3 GHz samples the first refinement misses
reflection and delay. The next two pass, reaching 63,737 free edges.
The final comparison also passes. These checks cover local XY sensitivity
only. Check terminal placement, depth, frequency resolution and hardware
independently before relying on absolute values.
