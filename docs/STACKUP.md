# KiCad stackup and material extraction

Run these commands in PowerShell from OpenEMLab. They use synthetic coupons with deliberately different materials. The reports are written locally.

```powershell
.venv\Scripts\python.exe -m emlab route examples/stackup.json --rate 6400 -o runs/stackup
.venv\Scripts\python.exe -m emlab route examples/stackup_mask.json --rate 6400 -o runs/stackup_mask
.venv\Scripts\python.exe -m pytest tests/test_stackup.py -q
```

## Check the extracted section

1. Review section.json before interpreting the loss curves. The importer checks layer order, trace geometry and reference coverage using the [board workflow](BOARD.md). Relative paths start in the working directory.
2. Read each of `below_layers` and `above_layers` starting at the trace and moving outward. In model.json, `materials.layers_bottom_to_top` instead follows the physical cross section from the lower plane upward. Each ply name includes its saved KiCad layer, a one-based sublayer number in file order and optional material name.
3. Check `route_metadata.warnings` for omissions and `route_metadata.overrides` for replaced assumptions. Inspect the actual section and the saved fills in KiCad. A warning-free import cannot rule out coupling to adjacent features.
4. Review the actual material values in model.json. At 6400 MT/s, the Nyquist marker in summary.json is 3.2 GHz. Confirm differential port order before comparing channel.s4p to a fixture.

### Unequal stripline

The [four-layer example](../examples/stackup.json) uses an 18 µm thick differential pair on In1.Cu. Both adjacent references carry GND. The saved sequence from F.Cu to In2.Cu is reversed above the signal so the first entry on each side touches the trace.

| Side | Reference | First ply at trace | Second ply at plane | Plane distance |
|---|---|---|---|---:|
| Above | F.Cu | P-B, 70 µm, εr 3.8 | P-A, 110 µm, εr 4.1 | 180 µm |
| Below | In2.Cu | C-A, 55 µm, εr 4.3 | C-B, 65 µm, εr 4.05 | 120 µm |

The dielectric between the traces at copper height uses `gap_material`. In this example P-B fills the gap. Omitting the entry selects the nearest lower ply. If its properties differ from the nearest upper ply, the extractor warns about this choice. The model uses a single fill across the trace height. Verify the pressed construction with the board manufacturer.

### Coated microstrip

The [outer-layer example](../examples/stackup_mask.json) uses two substrate plies, each retaining its own dielectric properties. On the back of a board the layer order is reflected so `below_layers` always runs from the trace toward the reference.

The default outer-layer model assumes air above the trace. Set `include_mask` to true to use F.Mask or B.Mask from the saved stackup as a continuous planar layer above the trace. By default the nearest mask material fills the gap. Use `gap_material` to change that fill. The coating thickness is interpreted as the thickness over the copper. Mask openings, edge profiles, local pooling and conformal coatings require a more detailed model.

## Material values and overrides

* The importer reads each saved dielectric row and its bare `addsublayer` separators in the [KiCad parser format](https://docs.kicad.org/doxygen/pcb__io__kicad__sexpr__parser_8cpp_source.html). Duplicate fields without a separator fail the study. Each ply needs positive thickness in millimetres, relative permittivity of at least one and a nonnegative loss tangent. For lossless media use zero explicitly.
* KiCad's `djordjevic_sarkar` selection maps to the [pair solver's wideband model](PAIR.md). The [KiCad stackup code](https://docs.kicad.org/doxygen/board__stackup_8cpp_source.html) stores `spec_frequency` in Hz. A wideband ply without a reference uses 1 GHz and raises a warning. Constant media ignore saved reference frequency. The material model and fallbacks are recorded in model.json.
* Study-level `er` and `tan_delta` replace the corresponding values for every substrate ply. Mask values remain independent. The global `dielectric_model`, `reference_hz`, `relaxation_low_hz` and `relaxation_high_hz` controls apply to the requested material model. A single global value may conceal intended differences between plies. To change one ply, edit a copy of section.json and run it using the pair command. Keep the summed heights consistent with the new thicknesses.
* The study passes `trace_roughness` and `plane_roughness` directly to the conductor models. Choose smooth, Hammerstad with `rms_um`, or Huray with `radius_um` and `surface_ratio`. Obtain parameters suitable for the foil and finish. A foil peak-to-valley rating does not directly give an RMS value. The importer does not infer roughness from copper color or finish.
* The extractor rejects curved or stepped signal routes, vias on the selected pair and incomplete references. Nearby coplanar reference copper, signal pads and other routed nets can generate warnings. Excluded features do not contribute capacitance, reflections or crosstalk. Use a full-wave model or a measured four-port network where these effects matter.

## Example checks

The two included 100 mm traces produced the following simulation results at 3.2 GHz with 50 Ω single-ended reference ports and the supplied material assumptions.

| Coupon | Differential impedance | Insertion loss | Near-end return loss | Group delay |
|---|---:|---:|---:|---:|
| Unequal stripline | 97.12 Ω | 1.86 dB | 39.04 dB | 666.7 ps |
| Coated microstrip | 90.79 Ω | 1.27 dB | 24.08 dB | 573.2 ps |

These are numerical regression examples. The geometries and materials differ, so the difference between rows cannot isolate mask or roughness effects. To evaluate one factor, rerun the same study changing just that input. No laboratory measurements are included.
