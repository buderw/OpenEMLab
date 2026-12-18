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
