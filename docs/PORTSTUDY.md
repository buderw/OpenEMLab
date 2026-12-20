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
