# Straight control and transition validation

Run `python -m emlab portstudy examples/portstudy.json -o runs/portstudy` from the project root. The [synthetic example](../examples/portstudy.json) intentionally includes an underresolved transition. Compare the control with the independent cross section first. Then inspect transition sensitivity separately.

## Inputs

* control takes a [cutout](CUTOUT.md) configuration for horizontal, uniform, straight PEC sheet traces. Both reference planes for stripline, or the single return for microstrip, must cover the entire window. The pair reader extracts the actual trace separation, plies and window length from the layout. The reference sets zero foil thickness and resistivity to match the sheet model.
* reference_cells sets the starting cells per dielectric height. The pair solver doubles that resolution for the reference. The 2D solver models a wide transverse region, while the 3D control uses the specified finite walls.
* Supply two to six levels inside each cutout configuration. Each level overrides mesh_mm, cells_per_ply, edge_refinement_mm, port_refinements or refine on the common configuration. Free edge count must strictly increase. A larger count alone does not imply adequate local refinement.
* Optional transition uses the control frequency grid and reference impedance. The example transition is a separate synthetic design. It has no assumed straight-line response. All solves use direct samples with physical reference planes. Use at least three frequencies.
* Supply project limits on absolute complex changes for reflection, transmission and conversion, and absolute group delay changes in ps. The example limits illustrate screening and carry no acceptance authority.

## Results

The sampled checks compare the two reference resolutions, the final 3D control against the fine reference, and each final mesh against its predecessor. The conversion metric uses all four common outputs from differential drives at both ends, including near-end conversion. A high transition conversion may be physical even when its change with mesh is small.

Inspect convergence.csv for real and imaginary scattering at every frequency for both drive directions. Transmission group delay is the negative phase advance between consecutive samples divided by their angular frequency separation. The CSV names both endpoints and charts use the midpoint. Deep transmission nulls and near-pi phase jumps stop evaluation. Undetected whole-cycle aliasing is possible, so refine frequency spacing independently.

On the synthetic stripline, repeating the study with control.port_refinements set to zero illustrates how a small linear solver residual can coexist with substantial port mismatch. Compare multiple terminal and volume refinements before selecting a configuration. This procedure measures numerical sensitivity and agreement between two models. Measurement correlation requires independently characterized hardware.

## Via edge refinement

Run both examples to separate the effect of local refinement from the global pitch.

```sh
python -m emlab portstudy examples/portstudy.json -o runs/portstudy
python -m emlab portstudy examples/portstudy_edges.json -o runs/portstudy_edges
```

The second study keeps the same control and adds a 0.06 mm edge refinement to the transition. Inspect the transition rows in summary.json. Between 1.2 and 0.9 mm global pitch, peak complex reflection change falls from about 0.139 to 0.016 with local refinement. The next step to 0.75 mm gives about 0.028. This reversal illustrates why one small change cannot establish convergence.

The acceptance table evaluates the last step in each study. At 0.75 to 0.6 mm with local refinement, transmission and delay pass. Reflection and conversion still exceed their example limits. These differences use linear complex wave amplitudes and delay in ps. They quantify mesh sensitivity on synthetic geometry only.

## Anchored mesh studies

The three studies below use the same physical board, terminal calibration, frequency samples and limits as the edge refinement example. Search for them in the workbench or run them explicitly. They are excluded from routine demo regeneration due to solver cost.

```sh
python -m emlab portstudy examples/portstudy_anchored.json -o runs/portstudy_anchored
python -m emlab portstudy examples/portstudy_depth.json -o runs/portstudy_depth
python -m emlab portstudy examples/portstudy_joint.json -o runs/portstudy_joint
```

Within control or transition, set `required_changes` to the number of consecutive final changes to check. The default is one. Each change gets its own four checks. All changes including earlier ones remain in summary.json. Evaluate the full history before accepting a result.

* **Anchored via convergence** holds the depth mesh fixed. The first step from 12 to 16 longitudinal cells exceeds the reflection and transmission limits. All three subsequent steps through 20, 24 and 32 cells pass. Both the anchored grid and the maximum resolution changed relative to the old example.
* **Via depth refinement** holds 16 longitudinal cells fixed. Moving from one to two subdivisions per dielectric changes transmission by about 0.0322, above the 0.02 limit. Moving from two to three changes it by about 0.00752. The first failure remains visible because this study checks both changes.
* **Via volume convergence** alternates in-plane and depth refinement. All three changes passed at 2, 6 and 9 GHz. Across the three steps, peak absolute complex changes were 0.00703 in reflection, 0.00769 in transmission and 0.00619 in conversion. Peak delay change was 0.148 ps. The largest solve had 63,034 free edges. The simulated geometry uses lossless metal sheets and the same fixed air layers throughout. Agreement across these samples does not establish broadband accuracy, boundary independence or hardware agreement.

## Automatic via refinement

Run `python -m emlab portstudy examples/portstudy_auto.json -o runs/portstudy_auto`
or select **Automatic via refinement** in the workbench. This is an opt-in
global refinement study for an extruded transition. It may take several minutes.

Replace the transition's manual levels with `auto_refine` from the
[example](../examples/portstudy_auto.json) and enable `anchor_grid`.
The solver starts with start_columns longitudinal intervals and
start_cells_per_ply subdivisions per dielectric. It alternates adding
column_step intervals and increasing each dielectric subdivision count
by one. Decreasing XY pitch also refines transverse gaps as needed.

Set max_levels from 3 through 8. Set required_changes to at least 2 and
less than max_levels. The solver stops at the first window in which
every change meets all four limits and the network samples satisfy the
passivity and reciprocity screens. Both XY and depth must change in that
window. Earlier errors remain visible. Check the chosen settings at
additional frequencies and with different air and sidewall boundaries.

An optional max_free_edges in the transition lowers the direct solver's
edge budget. A budget failure before the first solve aborts the study.
After a successful level, a mesh limit preserves previous results and
marks the study incomplete. Check refinement.stop in summary.json.
Only stable results include refinement.cutout, a direct cutout input
with the selected mesh and frequencies. A failed straight reference,
exhausted level count or exhausted mesh budget prevents selection.
