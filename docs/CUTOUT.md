# Routed KiCad field experiments

[Work plan](ROADMAP.md) · [Straight input](../examples/cutout.json) · [Transition input](../examples/transition.json) · [Regression tests](../tests/test_cutout.py)

See the [LPDDR5 via window study](LPDDR5.md) for the optional bisection mesh,
independent air and dielectric resolution, and increased direct solve budgets.

Run from the project root.

```powershell
.venv\Scripts\python.exe -m emlab cutout examples/cutout.json --rate 6400 -o runs/cutout
.venv\Scripts\python.exe -m emlab cutout examples/transition.json --rate 6400 -o runs/transition
```

The second synthetic board is a numerical fixture with two outer traces and one internal reference. Both traces bend before switching to the bottom through plated holes. The reference has a shared clearance opening. This is a test of geometry and connectivity. The dimensions do not describe a manufacturing recommendation.

[Port and boundary choices](PORTS.md) · [Via padstacks](PADSTACKS.md) · [Stack reduction](SHIELD.md) · [Adaptive sweeps](ADAPTIVE.md)

## Define a window

1. Save the board with zones filled. Prefer a small clean coupon. The importer checks the entire file before clipping. Visible copper graphics, unassigned conductors, unsupported pads or unplated holes in the window can prevent a solve.
2. Set bounds_mm to [minimum X, minimum Y, maximum X, maximum Y]. Keep both signal pairs normal to the constant-X faces. Choose one positive and one negative net. Each must intersect each port face in one contiguous strip. Set near_layers and far_layers to [signal layer, adjacent return layer]. The reference_net must cover the strip width at each end. A stripline can have a second adjacent return. Each distinct reference must continue through the window.
3. Set mesh_mm for the XY grid, cells_per_ply for through-thickness refinement, curve_tolerance_mm for planar simplification and air_mm for the height outside each outer foil. The local direct solve is capped at 24,000 tetrahedra and 17,000 unconstrained edge unknowns. Use 2 to 101 positive frequencies for direct sweeps. Adaptive mode accepts up to 4096 output frequencies.
4. Inspect the copper and barrel facet counts, port widths and material IDs in the summary. Check network reciprocity and passivity, then repeat with different grid spacing, clearance, air and feed locations. The report samples use deliberately small sweeps for verification. Use denser frequency coverage before computing time-domain responses.

## What the solver does

See also [vector port profiles](VECTOR_PORTS.md) and the optional
[unstructured volume mesher](LOCAL_MESH.md). The following description
covers the default extruded mesh.

The worker intersects all named copper with the rectangular region. A common polygon arrangement includes signal pads, filled pours, clearance boundaries, trace contours and drilled openings. The mesher extrudes triangles across the KiCad dielectric plies and splits each prism into three tetrahedra using consistent face diagonals. Ideal metal sheets constrain tangential electric field. Matching vertical walls connect the annular lands, with air in the drill. The dielectric model is evaluated per ply at each frequency. The default sheet model omits foil thickness, solder mask, connectors and discrete components. Options include [finite foil with exposed edge loss](FOIL_LOSS.md), [terminal refinement](PORTS.md) and first-order radiation. The default PEC calculation also omits resistive loss. Outer magnetic walls can affect results.

First-order Nédélec edge elements solve the frequency-domain curl-curl equation. Single-return ports use width-averaged voltage integrals. For dual-return stripline the default is a transverse electrostatic projection. The same profile injects current and tests voltage. Feed polarity reverses for the opposite board face. The four solutions share a sparse factorization at each frequency. Exports include single-ended S4P, complex S/Y/Z tables, differential and common-mode response and field.vtu. The VTU coordinates are millimetres. The electric field is the cell average of the first-frequency solution for opposite near-end voltage waves of ±1/√2 V, before any reference shift. It is not normalized to one watt.

With exp(+jωt), the optional four-element remove_delay_ps list multiplies each Sij by exp[jω(τi+τj)]. This moves matched lossless reference planes. It cannot correct launch mismatch. Leave offsets at zero unless the delays are independently determined. No TRL or measured calibration is applied.

## Optional conductor loss

Run `python -m emlab cutout examples/rough_transition.json --rate 6400 -o runs/rough_transition`. Set `conductor` to `perturbation`. Use `rho_ohm_m` for copper resistivity (default 1.724e-8) and specify `plating_mm` for windows containing vias. All foil and barrel thicknesses must be at least three skin depths at the lowest frequency. Apply [roughness settings](MATERIALS.md) independently to `trace_roughness`, `plane_roughness` and `barrel_roughness`. Plane means all planar metal on the named reference net. All other planar metal uses the trace setting. Barrels use a common setting. Both faces share the same impedance unless [face overrides](COUPLING.md) are specified.

The solver computes H = −curl(E)/(jωμ) for each unit incident voltage wave. On both sides of every marked face, form J = n × H separately. The first-order change to Sij is the sum of (Z₀/2) Zs ∫ Ji · Jj dA, without complex conjugation. The reported loss fractions use Z₀ Re(Zs) ∫ |Jdiff|² dA for a near differential excitation before reference shifting. The smooth comparison reuses identical fields. The solver rejects a correction with spectral norm above 0.05 as a numerical precaution. This threshold cannot establish accuracy.

Only the network receives the correction. The field file still contains PEC fields. Edge current crowding, thin plating and omitted foil sidewalls can bias both the magnitude and the distribution of loss. On the synthetic transition the 3.2 GHz roughness increment is about 0.003 dB, smaller than the observed mesh variation. Use it to exercise the workflow. No measured accuracy is implied.

Use `refine` for local XY constraints, for example `[{"bounds_mm":[13,9.9,13.4,10.5],"pitch_mm":0.15}]` inside the straight fixture. Each region must be inside the window with a pitch finer than the background. The resulting grid extends through the stack. See [channel checks](CHANNEL_CHECKS.md) for automatic pitch refinement and multi-study comparisons.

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

## Eight-pair windows

Use the [layout explorer](LAYOUT.md) or [OSFP study](OSFP.md) with a
`cutout` section. All 32 single-ended excitations use the same factored
system at each sample. Connectivity requires 16 distinct signal paths and
one common reference. The eight-pair preview limits are 34,000 tetrahedra
and 36,000 unconstrained edges. A direct solve may require considerable
memory. The original four-port limits still apply to single-pair jobs.

The [via sample](../examples/bank_vias.json) at 1, 2 and 3 GHz produced
31,704 tetrahedra and 35,306 free edges in the tested Windows environment.
The observed maximum relative residual was about 1.03e-9. These coarse
samples exercise the solver and port mapping only. Check mesh, frequency
and domain convergence independently. Copper sheets and drill walls use
the same approximations as the single-pair case. The model omits connector
bodies, contact geometry and arbitrary 3D solids.

## Audit terminal impedance without changing the network

For quasi_tem or wave feeds, `"port_refinements": "auto"` compares static
impedances at levels 2 and 3 separately at each end. The solver applies level 3
when the change exceeds 2%. Inspect `port_audit.applied_level` on each end's
first terminal. The level 3 trial must fit the port mesh limit. This test
does not establish volume mesh convergence. Unrefined stripline feeds emit
an advisory. Choose automatic refinement or an explicit audit separately.

For an explicit check on quasi_tem or wave feeds, add `"port_audit":{"levels":2,"max_relative_change":0.03}` to an unrefined job. The audit level must exceed port_refinements. The same upper limits apply to both settings. The audit is disabled by default.

Each end face gets a separate electrostatic refinement. The solver discards its trial terminal transform and retains the original Maxwell drive and observation. Examine port_audit in the first terminal record for each end. max_relative_change gives the largest relative impedance change between the selected level and the trial level for any linear combination of terminal currents. It is the largest absolute deviation from unity among the generalized eigenvalues of the two symmetric impedance matrices, with the trial matrix as denominator. last_relative_change repeats this check for the final trial refinement step. Either value above the supplied tolerance generates a warning. For two terminals the record also gives differential impedances in ohms.

This estimates sensitivity of a static terminal model. It cannot detect every propagation, material, modal or reference-plane error. Use the [control and transition study](PORTSTUDY.md) to compare complex scattering on successive volume meshes.

## Refining an extruded pair

Use `anchor_grid: true` to place transverse constraints at the conductor boundaries on the two terminal faces and at any edge offsets. Each remaining gap is bisected until its width is at most mesh_mm. The solver partitions the full longitudinal span into equal intervals of at most mesh_mm. This keeps the transverse constraints in place as pitch decreases for fixed geometry and edge offsets. Longitudinal lines and the tetrahedral mesh can still move between levels. Small gaps can create narrow elements. Inspect element quality, compare successive complex S values and check vertical resolution independently.

Set `large_mesh: true` to use initial budgets of 65,000 tetrahedra and 65,000 free edges for a differential pair or an eight-pair bank with the extruded mesher. Start with one frequency worker and measure peak memory before increasing concurrency. The original limits remain the default. Factorization memory depends strongly on connectivity and ordering. Start small, allow several minutes and check available memory before using this option. See the [validation cases](PORTSTUDY.md#anchored-mesh-studies).

## Local refinement around plated barrels

On an extruded cutout use a fixed refinement such as
`"via_refine": {"margin_mm": 0.16, "target_mm": 0.105, "passes": 3}`.
For each plated barrel the mesher takes the largest known circular land,
drill or backdrill radius and adds the margin. Footprint pins without
circular land dimensions use the bore, so include extra margin for the
actual pad and antipad. All regions must fit strictly inside the window.
All barrels, including local returns, participate. Overlapping regions
are combined. A window without barrels retains its original mesh.

Each pass marks the longest edge of each triangle intersecting this
region if longer than target_mm, then bisects that edge on both sides.
The terminal face subdivisions remain fixed. Use 1 through 5 passes.
Omitting target_mm marks eligible edges regardless of length. The
threshold is a stopping rule for marking. Short edges, cells outside the
region and frozen terminal edges may still limit accuracy. Refinement
extends through the stack in Z. Vary cells_per_ply separately. Gmsh
uses its own local refinement boxes.

Use the [hybrid workflow](HYBRID.md#local-via-convergence) to test
successive changes or vary via_refine between cutout studies in compare.
