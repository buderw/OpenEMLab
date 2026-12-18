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
