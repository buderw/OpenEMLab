# Differential backplane length prediction

Run from the project root with the environment active.

```sh
python -m benchmarks.field_holdout
python -m pytest -q tests/test_field_holdout.py
```

The script verifies the same three public [TE Connectivity measurements](https://www.ieee802.org/3/cd/public/channel/Reference_document_for_TE_Connectivity_Backplane_S-Parameter_Channels_07_28_16.pdf)
as the [two-length study](HARDWARE.md#differential-backplane). Missing inputs
are fetched from the [IEEE archive](https://www.ieee802.org/3/cd/public/channel/index.html)
and retained under runs/te_measured. Keep publisher files and output data
local. Open runs/field_holdout/report.html for curves, summary.json for
scores and comparison.csv for complex values. The tests use synthetic data.

## What the prediction uses

The middle channel is excluded from fitting. Existing studies already
examined this hardware, so this is a retrospective holdout. The example
uses a short and long channel to estimate the orientation of the launched
waves. For short and long differential chain matrices A and B, diagonalize
the quotient inverse(A) B. Track its forward eigenvalue from low frequency
to identify the two eigenvectors V. Predict the intermediate channel as

    A V diag(exp(-gamma d), exp(+gamma d)) inverse(V)

where d is the added backplane length beyond the short path, and gamma
comes from the odd mode of emlab.pair. The two simulated cases use the
[existing model settings](../examples/twoline.json) and the same endpoint
eigenvectors over the entire sweep. The nominal case has assumed geometry
and materials. The calibrated case fits effective material and roughness
parameters from endpoint data at 0.5 through 6 GHz. The interpolation
control uses endpoint eigenvalues directly in place of simulated
propagation. All three methods keep the short channel and assume shared
launches, reciprocal propagation and negligible common-mode coupling.
These are hybrid channel predictions. They cannot establish standalone
launch, via or 3D solver accuracy. The endpoint eigenvectors already
capture impedance transformations, so this test is insensitive to some
errors in simulated characteristic impedance.

## Measured comparison

The full grid spans 10 MHz through 25 GHz. Scores below cover the 1,900
samples above 6 GHz through 25 GHz. MAE denotes mean absolute error.
Delay is measured minus predicted, estimated from the linear slope of
unwrapped transmission phase error. No delay or magnitude correction was
applied. Complex RMS uses linear scattering amplitudes.

| Method | Insertion MAE (dB) | Wrapped phase MAE (deg) | Delay (ps) | SDD21 complex RMS | SDD11 complex RMS | SDD22 complex RMS |
|---|---:|---:|---:|---:|---:|---:|
| Nominal solver | 3.765 | 85.85 | 166.84 | 0.1540 | 0.0180 | 0.0215 |
| Endpoint-calibrated solver | 1.436 | 91.15 | 48.65 | 0.1897 | 0.0166 | 0.0182 |
| Measured interpolation | 0.290 | 90.91 | 47.39 | 0.1872 | 0.0165 | 0.0175 |

Calibration reduces insertion error and delay mismatch while increasing
complex transmission error. Even the measured interpolation leaves a
large phase discrepancy. Check physical lengths, reference planes and
launch repeatability before adjusting material parameters. The data alone
cannot identify the cause. Above 20 GHz through 25 GHz the calibrated
insertion MAE reaches 2.898 dB, versus 0.614 dB for interpolation. The
upper-band loss discrepancy remains unresolved.

## Separating propagation error from the common delay discrepancy

The relative_to_interpolation scores compare each solver with the endpoint
interpolation using the same launch basis. In this block the delay field
means interpolation minus solver. Above 6 GHz through 25 GHz, the calibrated
solver differs from interpolation by 1.27 ps in fitted delay and 3.14 degrees
in mean absolute wrapped phase. The corresponding magnitude difference
averages 1.20 dB. Most of the 48.65 ps discrepancy with the actual middle
channel persists even with measured endpoint propagation. Investigate
differences between the physical paths and their reference planes separately
from high-frequency attenuation. The interpolation is a diagnostic prediction
and is not independent hardware evidence.
