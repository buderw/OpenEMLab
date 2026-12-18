# PCB material correlation

Run from the project root with the Python environment active.

```sh
python -m benchmarks.itera
python -m benchmarks.stripline_materials
```

Each writes report.html and results.csv under runs/ followed by the module name.
Both use emlab.pair at 12, 24 and 36 cells per height, bulk copper resistivity
1.724e-8 ohm m, and the average of widely separated even and odd modes to
approximate a single line. The results below use the finest mesh. Neither
benchmark fits parameters or changes solver defaults.

## I-Tera modal attenuation

[Shlepnev and Nwachukwu, DesignCon 2012](https://www.simberian.com/AppNotes/14-WA2_Shlepnev_Nwachukwu_DesignCon2012_final.pdf),
pages 6-7, 11, 13 and 18. Figures 3-4 give as-built sections. The model uses
mean top and bottom widths and rectangular copper. The dielectric inputs
come from a separate smooth-copper experiment with wideband dispersion
referenced to 2 GHz. The loss targets are approximate manual readings of
the red stars in Figures 10-11 at 10, 20 and 30 GHz. These show four-inch
generalized modal transmission extracted from two line lengths. Compare
positive attenuation in dB using 20 alpha L / ln(10), excluding launches.

The original Hammerstad correction uses measured Rq of 2.6 um for RTF
and 0.68 um for VLP. It does not take the paper's separate RF parameter.
The selected faces are the trace underside for each microstrip and the
trace and plane facing the core for each stripline. L6 assumes the mirror
of the L3 arrangement. The all-face sensitivity run extends the same Rq to
every trace and plane face, including edges. The study does not establish
that every surface has that profile.

| Four-inch loss at 30 GHz, dB | Approx. measured | Smooth | Selected faces | All faces |
|---|---:|---:|---:|---:|
| 1080 RTF top | 4.4 | 2.55 | 3.13 | 4.06 |
| 1080 RTF L3 | 7.5 | 4.35 | 5.25 | 7.25 |
| 2116 VLP L6 | 6.1 | 3.99 | 4.72 | 5.96 |
| 2116 VLP bottom | 4.3 | 2.51 | 2.94 | 3.59 |

Across 12 points the approximate mean absolute errors are 1.46, 0.96 and
0.28 dB respectively. The largest change from 24 to 36 cells was 0.028 dB.
Plot reading, geometry, face assignments and quasi-TEM dispersion limit
accuracy. The laminate and geometry also change with foil, so the differences
between lines cannot be attributed to foil alone.

## Effective permittivity from phase

[Simonovich, Tables 1-2 and Figures 15 and 17](https://wildrivertech.com/wp-content/uploads/2020/05/Practical-Method-Model-Effective-Permittivity-and-Phase-Delay-Due-to-Conductor-Surface-Roughness-white-paper-20170128.pdf).
Use nominal widths and rectangular traces with prepreg beside the metal.
At 10 GHz calculate (beta c / (2 pi f)) squared including smooth skin effect.
Compare with the published measurement-derived effective permittivity.

| Laminate | Measured | Nominal | Equation 15 |
|---|---:|---:|---:|
| FR408HR RTF | 3.761 | 3.6306 | 3.7320 |
| N4000-13EP | 3.867 | 3.7893 | unavailable |

Equation 15 scales each dielectric Dk by h / (h - 2 Rz). Use 3.048 um
for the core and 4.445 um for the prepreg on FR408HR. This is a phase
experiment only. The Nelco text says VLP while Table 2 says RTF and
reports drum Ra instead of Rz. Leave the correction unset.

## Additional evidence

[Manukovsky and Shlepnev, EPEPS 2019](https://www.simberian.com/AppNotes/Manukovsky_Shlepnev_EPEPS2019.pdf)
shows Megtron 7 HVLP sections and measured curves. The reported model
parameters were extracted from the measurements and the impedance statistics
describe simulations. Use this for replication only unless separate holdout
data becomes available.

## Broadband loss and individual copper faces

Run `python -m benchmarks.foil_sweep` to create runs/foil_sweep/report.html
and sweep.csv. This uses 24 cells per height and 60 approximate readings
from the same four I-Tera plots over 10 to 45 GHz. The archived readings
make the benchmark offline. To regenerate them with Poppler installed, run
`python -m benchmarks.digitize_itera`. This checks the PDF hash, renders
page 11, isolates the red measurement markers in calibrated plot regions,
and checks the output against the original 12 manual readings. Plot
resolution, overlapping markers and the second red curve in Figure 11
limit precision. Stored decimals preserve the extraction for regression.

| Mean absolute error in dB | Selected faces | All faces |
|---|---:|---:|
| Smooth | 2.02 | 2.02 |
| Original Hammerstad | 1.41 | 0.45 |
| Modified Hammerstad | 1.65 | 0.97 |
| Causal Hammerstad | 1.65 | 0.97 |

The two added Hammerstad variants use the paper's profilometer RF values
of 1.85 for RTF and 1.3 for VLP. Their similar loss follows from their
shared resistance. See [material models](MATERIALS.md) for the phase
difference. The single-face charts apply causal Hammerstad to one face
at a time. Each point shows the change relative to smooth copper.
The measurements constrain the total loss only. The lower all-face
error does not uniquely identify any individual surface.

## Differential channels and vias

* `python -m benchmarks.te_vias` downloads the two public archives linked
  by [TE in IEEE 802.3](https://www.ieee802.org/3/100GEL/public/18_01/tracy_100GEL_01a_0118.pdf)
  when files are missing. File hashes pin the 12 through channels.
  The script assumes alternating ports from the low-frequency through
  paths. It checks complex mixed-mode matrices against scikit-rf with
  the same ordering. The median of the other five lanes predicts each
  lane in turn. Mean absolute insertion-loss differences through 30 GHz
  are 0.16 dB for microvia paths and 0.32 dB for long barrels. This
  estimates lane variation across the complete channel. The groups
  differ in layer, signal direction and launches. Their difference cannot
  establish the loss of a via in isolation. See runs/te_vias/report.html.
* `python -m benchmarks.via_roughness` solves the synthetic
  [differential transition](../examples/causal_via.json) on five meshes,
  with wave ports and first-order metal loss. At 4 GHz the finest mesh
  gives 0.0518 dB insertion loss against 0.0453 dB for smooth metal.
  The two finest meshes differ by 3.5 dB in near return loss and 9 dB in
  mode conversion. Treat both as unconverged. See runs/via_roughness/report.html.
  For full four-port output on the example mesh use
  `python -m emlab cutout examples/causal_via.json -o runs/causal_via`.
* [Polar's coupon study](https://www.polarinstruments.com/support/si/AP8182.html)
  includes differential stripline and VNA results. The published charts
  still need unambiguous mapping to geometry and foil inputs for independent
  validation. No TE measurement was used to tune the synthetic example.
