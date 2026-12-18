# Dielectric plies and copper roughness

Use [materials.json](../examples/materials.json) to compare smooth foil against rough foil on an asymmetric stripline. All dimensions and material properties in this example are synthetic. For board studies, use the fabricator's pressed thickness, dielectric data at the quoted measurement frequency and foil parameters measured on the relevant side.

```powershell
.venv/Scripts/python.exe -m emlab pair examples/materials.json --rate 6400 -o runs/materials
```

The report shows insertion and return loss. In model.json, materials.layers_bottom_to_top records the resolved stack and modes.odd.layer_participation shows the electric energy fraction in each region for differential excitation. The mode's nominal impedance and propagation time come from the static field solve. Delay in the report includes the frequency response and mismatch.

## Specify the layer stack

| Key | Meaning |
|---|---|
| below_layers | Array starting at the trace underside and ending at the lower reference plane |
| above_layers | Array starting at the trace top and ending at the upper reference plane for stripline, or ending at air for coated microstrip |
| thickness_mm | Inside a ply, the positive dielectric thickness in millimetres. At the top level, the copper thickness in millimetres |
| height_mm and top_height_mm | Optional consistency checks when the corresponding layer arrays are supplied. The total must equal the sum of ply thicknesses. Only stripline accepts top_height_mm |
| gap_material | Material around and between traces within the copper height. Its thickness follows the trace thickness |
| er and tan_delta | Relative permittivity Dk ≥ 1 and dimensionless loss tangent Df ≥ 0. Enter 0.012 for 1.2%. Df defaults to zero |
| dielectric_model | constant or wideband, independently selectable per material |
| reference_hz | Frequency where the supplied Dk and Df apply to a wideband dielectric, default 1 GHz |
| relaxation_low_hz and relaxation_high_hz | Positive bounds on the Debye relaxation distribution, default 1 kHz and 1 THz. They must bracket the reference frequency |

Each array holds 1–32 plies. A ply accepts name, thickness_mm, er, tan_delta and the model settings above. Top-level properties supply defaults. Explicit ply properties take precedence. Setting a ply to constant clears inherited wideband frequencies. A top-level homogeneous specification still works without arrays.

For example, two 40 µm and 60 µm lower plies, with the 40 µm ply next to the traces, are entered as follows.

```json
{
  "below_layers": [
    {"name":"Bondply", "thickness_mm":0.04, "er":3.45, "tan_delta":0.009},
    {"name":"Core", "thickness_mm":0.06, "er":3.9, "tan_delta":0.012}
  ]
}
```

A stripline's gap defaults to the nearest lower dielectric. A microstrip defaults to air in the gap, or the first upper ply when a coating is present. Supply gap_material explicitly for a different resin or mask. A coating is a planar film above the entire trace elevation. Its geometry omits sidewall contours and variations around etched copper. Refer to [the KiCad importer](BOARD.md) for extracted layer assumptions.

## Field and frequency model

The 2D mesh places a boundary at every dielectric interface. Permittivity enters the element matrix individually for every ply. In each mode the electric energy fraction pᵢ equals that region's share of the integrated ε|E|² across the section. Fractions sum to one including air. To first order, a 1% relative change in a ply's Dk changes the mode capacitance by pᵢ percent.

A constant material uses εᵣ(1 − j Df). For timing work the [Djordjevic–Svensson wideband model](https://scikit-rf.readthedocs.io/en/latest/api/media/generated/skrf.media.definedAEpTandZ0.DefinedAEpTandZ0.html) uses a logarithmic relaxation distribution anchored at the material's specified reference. The code uses exp(+jωt), so a passive dielectric has negative imaginary permittivity. The fitted high-frequency Dk must remain at least one.

The quasi-static frequency sweep uses C(f) = Cnom × Σ pᵢ εᵢ(f)/Dkᵢ with participation fixed at the nominal field solution. This is a perturbation approximation for dissimilar dispersive plies. The 3D field worker uses each complex material directly at each solved frequency. Both models assume isotropic dielectrics and ignore local weave geometry.

## Choose trace and plane texture

Trace and plane settings are independent. The defaults use smooth copper. Resistivity rho_ohm_m is in Ω m and must be positive for either rough model. Setting a conductor to perfect conductivity disables its skin loss and requires smooth surfaces.

```json
{
  "trace_roughness": {"model":"huray", "radius_um":0.4, "surface_ratio":1.2},
  "plane_roughness": {"model":"hammerstad", "rms_um":0.6}
}
```

* **smooth** takes no extra keys. The thick-metal sheet impedance is (1+j)Rs where Rs = √(π f μ₀ ρ) and the skin depth δ = ρ/Rs.
* **hammerstad** takes rms_um in **micrometres**. The [Hammerstad–Jensen correction, equation 11.83](https://qucs.sourceforge.net/docs/technical/technical.pdf#page=172) adds Rs × (2/π) atan(1.4 (RMS/δ)²) to resistance. This model omits the accompanying phase change. Do not use RMS, mean roughness Ra and peak-to-valley Rz interchangeably.
* **huray** takes one positive sphere radius radius_um in **micrometres** and a nonnegative dimensionless Hall–Huray surface_ratio = 4πa²N/Aflat. With u = a/δ, the excess impedance divided by Rs is 1.5 × surface_ratio × [u² + j u(u+1)] / [u² + u + 0.5]. Its real component matches the [snowball loss equation](https://www.ieee802.org/3/bj/public/tools/Reference__DkDf_AlegbraicModel_v2.04.pdf#page=15). Its imaginary component supplies the [causal phase correction](https://ansyshelp.ansys.com/public/Views/Secured/Electronics/v252/en/Subsystems/Q3DExtractor/Content/HFSS/HurayModel.htm). Use a measured or fitted radius and area ratio. An RMS value alone does not determine them.

In the 2D model each excess sheet impedance is weighted by the squared normalized surface current from the vacuum field solution. The existing finite trace DC resistance remains unchanged and the ground planes still have zero DC resistance. The 3D solver applies the surface impedance directly and requires sufficiently thick conductors. Both use effective surface models. Use face_roughness to override individual faces. Using Df extracted from total measured channel loss can double-count conductor roughness.

## Additional roughness models

* **modified_hammerstad** takes rms_um and roughness_factor (RF at least 1).
  The [DesignCon correction, Eq. 4](https://www.simberian.com/AppNotes/14-WA2_Shlepnev_Nwachukwu_DesignCon2012_final.pdf#page=16)
  multiplies the smooth impedance by 1 + (RF - 1) (2/pi) atan(x), where
  x = 1.4 (RMS / skin depth) squared. This frequency-dependent real multiplier
  does not enforce causality.
* **causal_hammerstad** has the same resistance. Its excess reactance comes
  from the impedance dispersion integral, assuming the same loss law across
  all positive frequencies. This continuation is specific to OpenEMLab.
  It does not guarantee causality of the rest of the channel or a more
  accurate loss fit.
* **multi_huray** takes a populations array with 1 to 32 entries. Each
  entry supplies radius_um and surface_ratio for one population relative
  to the same flat area. Excess impedances add to one smooth baseline.
  Avoid counting the same population twice.

See the [wave-port example](../examples/causal_via.json) and
[broadband measurements](STRIPLINE_MATERIALS.md). For a 2D pair, a
surface override can be written as follows.

```json
{
  "face_roughness": {
    "trace_bottom": {"model":"causal_hammerstad","rms_um":0.68,"roughness_factor":1.3},
    "plane_lower": {"model":"multi_huray","populations":[
      {"radius_um":0.2,"surface_ratio":0.4},
      {"radius_um":0.5,"surface_ratio":0.1}
    ]}
  }
}
```

## Reproducible checks

The 100 mm example at 6400 MT/s has the following calculated results at 3.2 GHz. For the smooth comparison remove both roughness objects.

| Cells per height | Nominal differential Ω | Insertion loss, smooth dB | Insertion loss, rough dB | Group delay, rough ps |
|---:|---:|---:|---:|---:|
| 8 | 97.307 | 1.436 | 1.632 | 632.20 |
| 16 | 97.820 | 1.465 | 1.668 | 632.34 |
| 32 | 97.978 | 1.474 | 1.679 | 632.38 |

At the default mesh this particular roughness assumption increases insertion loss by about 0.20 dB. The phase estimate includes only the Huray part of the roughness correction. These results demonstrate sensitivity to input and mesh choices. Physical accuracy still requires measurement against the actual stackup.

```powershell
.venv/Scripts/python.exe -m pytest -q tests/test_materials.py tests/test_pair.py tests/test_stackup.py
```

The tests compare field energy fractions with finite differences in capacitance after re-solving each perturbed stack. They also check the one-skin-depth values of both roughness laws, DC limits, passivity, material order, coating response, per-layer loss and unit errors.

## Dielectric library, explicit poles and tables

Run `python -m emlab pair examples/library.json --rate 6400 -o runs/library`. Each explicit ply can use a `material` name in place of dielectric parameters. The synthetic demo_core and demo_resin entries are defined in emlab/materials.py. A top-level `material_library` dictionary can supply or replace entries. Use measured values for actual material decisions. The output resolves the selected properties for each ply.

* `debye` takes `epsilon_infinity` and a list of `poles`, each containing nonnegative `delta_er` and positive `relaxation_hz`. Each pole adds Δε/(1+jf/fᵣ).
* `tabulated` takes an ascending `table` of [Hz, Dk, Df] rows. It interpolates Dk and Df separately in linear frequency and forbids extrapolation. A table does not guarantee a causal broadband model.
* Both evaluate nominal Dk and Df at `reference_hz`, default 1 GHz. The reference determines field participation in the quasi-static model. The 3D coupon evaluates complex permittivity at each frequency.

`stackup.csv` lists computational dielectric regions from bottom to top, including gap fill and artificial air where applicable. The optional `fabrication_limits` object supports min_width_mm, min_gap_mm, min_ply_mm and max_trace_aspect (copper thickness divided by width). The example intentionally violates two limits. These checks cover the selected cross-section only.
