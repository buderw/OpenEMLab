# Routed KiCad field experiments

[Work plan](ROADMAP.md) · [Straight input](../examples/cutout.json) · [Transition input](../examples/transition.json) · [Regression tests](../tests/test_cutout.py)

Run from the project root.

```powershell
.venv\Scripts\python.exe -m emlab cutout examples/cutout.json --rate 6400 -o runs/cutout
.venv\Scripts\python.exe -m emlab cutout examples/transition.json --rate 6400 -o runs/transition
```

The second synthetic board is a numerical fixture with two outer traces and one internal reference. Both traces bend before switching to the bottom through plated holes. The reference has a shared clearance opening. This is a test of geometry and connectivity. The dimensions do not describe a manufacturing recommendation.

## Define a window

1. Save the board with zones filled. Prefer a small clean coupon. The importer checks the entire file before clipping. Visible copper graphics, unassigned conductors, unsupported pads or unplated holes in the window can prevent a solve.
2. Set bounds_mm to [minimum X, minimum Y, maximum X, maximum Y]. Keep both signal pairs normal to the constant-X faces. Choose one positive and one negative net. Each must intersect each port face in one contiguous strip. Set near_layers and far_layers to [signal layer, adjacent return layer]. The reference_net must cover the strip width at each end. Both return electrodes must be physically connected in the window.
3. Set mesh_mm for the XY grid, cells_per_ply for through-thickness refinement, curve_tolerance_mm for planar simplification and air_mm for the height outside each outer foil. The local direct solve is capped at 24,000 tetrahedra and 17,000 unconstrained edge unknowns. Use 2 to 101 positive frequencies.
4. Inspect the copper and barrel facet counts, port widths and material IDs in the summary. Check network reciprocity and passivity, then repeat with different grid spacing, clearance, air and feed locations. The report samples use deliberately small sweeps for verification. Use denser frequency coverage before computing time-domain responses.

## What the solver does

The worker intersects all named copper with the rectangular region. A common polygon arrangement includes signal pads, filled pours, clearance boundaries, trace contours and drilled openings. The mesher extrudes triangles across the KiCad dielectric plies and splits each prism into three tetrahedra using consistent face diagonals. Ideal metal sheets constrain tangential electric field. Matching vertical walls connect the annular lands, with air in the drill. The dielectric model is evaluated per ply at each frequency. This first implementation omits foil thickness, roughness, solder mask, plating loss, connectors, discrete components and radiation boundaries. Outer magnetic walls can affect results.

First-order Nédélec edge elements solve the frequency-domain curl-curl equation. Four width-averaged voltage integrals extend to adjacent reference planes. Their transposes inject sheet currents. Feed polarity reverses for the opposite board face. The four solutions share a sparse factorization at each frequency. Exports include single-ended S4P, complex S/Y/Z tables, differential and common-mode response and field.vtu. The VTU coordinates are millimetres. The electric field is the cell average of the first-frequency solution for opposite near-end voltage waves of ±1/√2 V, before any reference shift. It is not normalized to one watt.

With exp(+jωt), the optional four-element remove_delay_ps list multiplies each Sij by exp[jω(τi+τj)]. This moves matched lossless reference planes. It cannot correct launch mismatch. Leave offsets at zero unless the delays are independently determined. No TRL or measured calibration is applied.

## Numerical sensitivity

The following runs use 3.1, 3.2 and 3.3 GHz to evaluate the central derivative. Other settings are unchanged. The reports use wider sample spacing, so their derivative estimates differ.

| Fixture | XY pitch mm | Tetrahedra | IL dB | Near RL dB | Delay ps |
|---|---:|---:|---:|---:|---:|
| Straight | 0.40 | 2,376 | 0.202 | 14.23 | 25.12 |
| Straight | 0.29 | 4,680 | 0.142 | 15.90 | 24.69 |
| Straight | 0.22 | 6,840 | 0.175 | 14.87 | 25.44 |
| Transition | 0.65 | 8,280 | 0.303 | 12.32 | 34.99 |
| Transition | 0.51 | 9,216 | 0.286 | 12.64 | 34.99 |
| Transition | 0.44 | 9,888 | 0.251 | 13.22 | 34.82 |

The transition's two finer grids differ by 0.035 dB IL and 0.58 dB RL. Mode conversion changes by over 20 dB. The straight and transition fixtures have different launch geometries, lengths and stacks, so subtracting these results cannot isolate via loss. Treat reflection and conversion as unconverged. Independent correlation with calibrated ports and measured structures is outstanding.
