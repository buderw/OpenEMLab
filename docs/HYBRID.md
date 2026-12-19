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
