# Maxwell controls and experimental solver options

Use the normal project environment for native runs. The independent solvers
are optional. Keep their environments separate from the project environment.

## Uniform line

The control uses the dimensions, permittivity and six frequencies from
`examples/wave.json`. The FEM comparison uses a 2 by 1 by 12 grid. The
analytic reference is the complex propagation factor of a matched TEM line.
The two FEM codes use different conventions for polynomial order.

| Solver | Free unknowns | Peak absolute complex S21 error |
| --- | ---: | ---: |
| Native order 1 | 125 | 0.000532 |
| Native order 2 | 786 | 0.00000426 |
| NGSolve order 0 | 125 | 0.000532 |
| NGSolve order 1 | 250 | 0.00805 |
| NGSolve order 2 | 1179 | 0.00000955 |

For [NGSolve](https://docu.ngsolve.org/latest/i-tutorials/unit-2.4-Maxwell/Maxwell.html)
install `ngsolve==6.2.2608 mkl==2026.3.0 numpy==2.5.5` in a separate
environment. Run `python -m benchmarks.ngsolve_tem` there. This uses MKL
PARDISO. No speed comparison is implied.

For [openEMS](https://docs.openems.de/en/stable/install/manual_install.html)
install the matching openEMS 0.37.0 and CSXCAD wheels and point
`OPENEMS_INSTALL_PATH` and the DLL search path at the extracted installation.
Run `python -m benchmarks.openems_tem` in that environment. The measurement
is a downstream to upstream voltage ratio between two probes separated by
30 mm. The FDTD grid extends beyond the probes into matched layers. Peak
complex errors were 0.00113 and 0.000196 at 0.75 and 0.375 mm axial spacing.
This check does not extract reflection or separate returning waves.

Run `python -m benchmarks.tem_order` in the project environment to read
NGSolve results and any available FDTD runs and generate
`runs/tem_order/report.html`. These are analytical controls, not hardware
correlations.

## Native options

* `element_order: 2` uses 20 local functions with two per edge and two per
  triangular face. It works in the TEM fixture and on fixed PEC cutouts with
  explicit `single` or `split` feeds. The legacy free edge count is the free
  unknown count for this order. Start small because direct fill can grow rapidly.
* `z_pml: {"depth_mm": 3, "strength": 2, "cells": 6}` adds quadratic complex
  stretching beyond the air regions with PEC backing. Choose depth and
  strength for the band and check convergence. This experimental option
  requires a fixed extruded PEC cutout with single or split feeds and PMC
  lateral walls. It does not absorb on the lateral walls. The separate
  normal-incidence PML control checks complex reflection against the
  analytically continued short-circuited line.
* `factorization: "partitioned"` uses two CPU subdomains with a dense
  Schur complement of up to 1500 interface and port unknowns. It falls
  back to a pivoted global solve on numerical failure. Inspect
  `pivot_fallback_indices` and the original system residual. No large-board
  speedup has been established.
* `factorization: "projected"` caches reduced stiffness, material and
  radiation operators between changes of the snapshot basis. Uses one
  sweep worker. Every candidate still undergoes the full residual check.
* `adaptive_mesh.vertical_passes` adds up to 12 sequential splits after XY
  adaptation. Each pass bisects the slab with the greatest aggregate field
  jump score. Two consecutive small S changes stop the loop. The independent
  vertical check bisects every final slab. Inspect each flag separately.

## PCB runs

After staging the [filter baseline](VNA_CANDIDATES.md), run
`python -m benchmarks.teray_vertical`. Seven planar passes followed by
four vertical passes yielded a 0.503 maximum cross-grid complex difference.
The two center samples agreed within 0.082 dB. The final vertical changes
were 0.329 and 1.222, far above 0.01. Neither result is converged.
See `runs/teray/slabs.html`.

Run `python -m benchmarks.aisler_matching` to generate both the simplified
and native matching-section models. The latter reads the original layout,
retains three layers above and including the solid return, fills cleared
inner copper with prepreg and exports `runs/aisler/native.s2p`. Its finite
foil, port and material choices differ from the simplified benchmark.
The model excludes the connector body and castellations. Cutout import
supports closed oval plated holes with offset copper and rejects castellated
drills intersecting the window. Other solvers retain their slot restrictions.
