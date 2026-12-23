# Finite foil conductor loss in routed cutouts

Run `python -m emlab cutout examples/foil_loss.json -o runs/foil_loss` to
compare edge roughness with a smooth control. The [example](../examples/foil_loss.json)
also enables two levels of [terminal refinement](PORTS.md).

Set `finite_foil` to true to extrude copper at the thickness recorded in the
board. The default PEC solve captures geometric effects. Set `conductor` to
`"perturbation"` to estimate loss and the reactive correction from the same
PEC fields. The following additions work with the synthetic
[stripline control](../examples/port_control.json).

```json
{
  "finite_foil": true,
  "foil_fill": {"In1.Cu": {"er": 4.1, "tan_delta": 0}},
  "cells_per_ply": 1,
  "edge_refinement_mm": [0.075],
  "frequency_hz": [2000000000, 6000000000],
  "conductor": "perturbation",
  "face_roughness": {"trace_edge": {"model": "hammerstad", "rms_um": 2}}
}
```

Supply dielectric fill for each retained internal copper layer. Exterior
gaps default to air. Specify `plating_mm` for vias. Follow the
[routed loss limits](CUTOUT.md) on skin depth and correction magnitude.
CPU solves support parallel [adaptive sweeps](ADAPTIVE.md). Backdrills require sheet geometry.

## Reading the results

Each entry in `loss_fractions` gives dissipated power as a fraction of
incident power for near-end differential excitation at one frequency.
Only exposed surfaces appear. Reference-net copper uses `plane_roughness`
and other foil uses `trace_roughness`. The [material models](MATERIALS.md)
default to smooth copper. Use these keys in `face_roughness` to override
individual groups.

| Trace | Plane | Exposed surface |
| --- | --- | --- |
| `trace_top` | `plane_top` | Facing F.Cu |
| `trace_bottom` | `plane_bottom` | Facing B.Cu |
| `trace_edge` | `plane_edge` | Vertical walls including gaps and clearances |

Each triangle contributes the tangential magnetic field of its adjacent
air or dielectric tetrahedron. Interior copper facets and artificial
cross sections at window boundaries contribute nothing. Via barrels
remain sheets with `barrel_roughness`. Both field sides contribute between
lands. At a land contact only the bore side contributes, under `barrel`.

The smooth control (`smooth_real`, `smooth_imag`) keeps the same finite
geometry and resistivity. The correction holds PEC currents fixed.
Sharp corners concentrate current, so refine edges and compare the
loss fractions as well as the S-parameters before using the estimate.
The coarse example demonstrates configuration only.

## Verification

Run `python -m pytest -q tests/test_foil_loss.py` from the repository root.
The tests check known rectangular areas and contact accounting. For the
lossless dielectric stripline they compare integrated loss to the linear
change in outgoing wave power, excluding the quadratic correction term.
These are internal consistency checks without hardware correlation.
