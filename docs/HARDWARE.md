# Correlation with measured PCBs

See [open meanders and VNA reflection](MEANDERS.md) for two direct
3D open-trace comparisons and their measurement limitations.

See the [public coupon inventory](COUPONS.md) for additional measured channels, foil comparisons and geometry sources.

Run these optional benchmarks in the Python environment from the project root.
They download measurements from the publishers only on the first run, verify
SHA-256 hashes and store files under the ignored `runs` directory. The code
does not upload measurements. The offline tests use synthetic networks.

```powershell
python -m benchmarks.mtrl
python -m benchmarks.backplane
```

Each study writes `report.html`, `comparison.csv`, `summary.json` and an input
hash manifest. Each error is an unweighted mean absolute difference across
the selected frequency samples unless marked RMS. The plotted S magnitudes
use signed dB. Their absolute errors equal errors in the corresponding
positive loss convention. Near a reflection null the dB error may be large
even when the absolute complex error is small.

## FR-4 stepped microstrip

[Ziad Hatab's board and measurements](https://github.com/ZiadHatab/SMA-PCB-mTRL-kit/tree/031c6947e991b8d8807231ca0fbf627c27d32279)
include calibration standards and a separate stepped line. The top-copper
Gerbers give about 2.94 mm for the standards and a 0.88 mm wide, 20 mm
long narrow section. The benchmark uses 0.1–14 GHz, within the author's
recommended region. It uses the switch terms, five line lengths and a
flush short in scikit-rf's NIST multiline TRL implementation. Treat the
calibrated reference as the line impedance. The raw file reference
label does not set the physical impedance of the calibration line.

Run `python -m emlab mtrl examples/mtrl.json -o runs/mtrl` after download.
The [study](../examples/mtrl.json) approximates an isolated line using the
mean of widely separated even and odd modes. Check their impedance split
in the summary. The model uses the nominal substrate thickness as dielectric
height and assumes 35 µm smooth copper, Dk 4.4 and loss tangent 0.02 at
1 GHz. Actual foil, mask, pressed height and loss are uncertain. Both
baseline models use wideband material dispersion. The second adds
Kirschning–Jansen microstrip dispersion via scikit-rf to phase and impedance.
A uniform mismatched line represents the step unless the optional
parasitic model is enabled.

The optional `fit_band_hz` minimizes the real and imaginary propagation
constant residuals, each normalized by the corresponding measured vector
norm. Only calibration-line data from 0.5–3 GHz enters the fit. The stepped
trace stays separate. The resulting Dk and loss tangent are effective
parameters for this assumed geometry. Do not transfer them to a laminate
database. Review upper-band errors independently and inspect the remaining
attenuation discrepancy.

## Differential backplane

See the [field solver holdout](FIELD_HOLDOUT.md) for a comparison of simulated propagation and measured interpolation on the intermediate channel.

The [IEEE 802.3cd channel archive](https://www.ieee802.org/3/cd/public/channel/index.html)
hosts [TE Connectivity's measured backplane channels](https://www.ieee802.org/3/cd/public/channel/Reference_document_for_TE_Connectivity_Backplane_S-Parameter_Channels_07_28_16.pdf).
The benchmark reads only the G14/G15 through paths. Keep publisher data
local. The measured channels include daughtercards, fixtures, connectors
and vias. The analysis uses the positive samples up through 20 GHz.
Port order follows the file comments. The [example](../examples/twoline.json)
records only the varying backplane lengths. The shared daughtercard lengths
cancel in the difference.

Run `python -m emlab twoline examples/twoline.json -o runs/twoline` after
download. The two checks answer different questions.

1. **Propagation versus field model.** Transform each four-port into mixed
   modes and retain the differential two-port. For identical fixtures, the
   short-inverse times long chain matrix has the same eigenvalues as the
   added line. Track the forward eigenvalue from low frequency and divide
   its negative complex log by length difference. Compare with the odd
   mode of a 2D stripline. Width and spacing follow the published board.
   Reference spacing, copper thickness, smooth surfaces, Dk and loss
   tangent are modeling assumptions. Phase delay means β/ω per length.
2. **Held-out channel.** Raise the measured chain quotient to the fractional
   intermediate length using the tracked phase branches, then restore the
   short channel. Compare with the independently measured middle channel.
   The prediction uses the two endpoint measurements. It does not use
   the 2D solver or a 3D model of either connector. Inspect magnitude,
   complex RMS and wrapped phase error together. The slope of unwrapped
   phase difference estimates the delay mismatch. Raw scores always retain the original delay.
   A separate optional diagnostic measures residuals after calibration.

With your own files, use identical launches and a shared, dense frequency
grid starting near DC. Specify one-based near+, near−, far+, far− port
numbers. A positive incremental length and an approximate effective
permittivity are required. Closely spaced roots, very weak transmission,
mode conversion, branch ambiguity and differences in launches can spoil
the extraction. Repeat with another length combination. The two-length
method is experimental and carries no standards compliance claim.


## Checking calibration on other frequencies

Run `python -m benchmarks.alignment`. Open `runs/alignment/report.html`
for the original band and `runs/alignment/extension.html` for the extra
500 samples above 20 GHz through 25 GHz. Reuse the inferred uniform
cross section with
`python -m emlab pair runs/alignment/calibrated_pair.json -o runs/fit-replay`.
The replay excludes fixtures and connectors. Its length equals the
difference between the measured endpoint lengths.

The original assumed geometry produces a much lower impedance than
the long-channel TDR plateau. The example retains this baseline. The
`endpoint_fit` alternative assumes symmetric 0.25 mm dielectric spacing,
18 µm copper and a fixed 0.15 µm Huray radius. These choices were explored
on the original band. The optimizer uses only endpoint propagation data
from 0.5 to 6 GHz to estimate Dk, loss tangent and a shared effective
surface ratio. The fit weights attenuation and phase by their respective
vector norms. It rejects parameters on the search bounds. Changing the
assumed radius can shift the ratio substantially. These effective values
include systematic measurement and geometry errors.

The TDR check uses only the long channel through 6 GHz and a 250 ps
rise time. The selected 2.4–3.4 ns gate is specific to this board.
A difference exceeding 10% between static differential impedance and
the gated median fails this consistency check. This engineering guard
is not a manufacturing tolerance. A measured plateau includes losses
and upstream discontinuities. The mesh check repeats the same parameters
at 24, 32 and 48 cells per dielectric height. It reports the largest
change from the original mesh across the full band without refitting.

`delay_fit_band_hz` estimates a single phase slope from the middle
channel at 0.5–3 GHz. The diagnostic applies only this delay to
transmission. It preserves magnitude, leaves Sdd11 alone and reports
all unadjusted scores. An offset can reflect physical length, fixture
differences or calibration. The dataset cannot distinguish these causes.
The extension reuses both the effective stack and delay without refitting.
Only the field-model comparison tests simulated propagation. The channel
interpolation still requires measured endpoints.

## Optional microstrip corrections

`complex_kirschning` evaluates the dispersive correction using complex
permittivity and the lossy propagation constant. This experimental
continuation is checked for positive attenuation and impedance. It is
not a broadband causality test. `step_parasitics` adds mirrored series
inductors and a shunt capacitor at each width transition using the
[Qucs microstrip step equations](https://qucs.sourceforge.net/tech/node80.html).
The narrow width to height ratio differs from the published inductance
accuracy condition. Compare both versions. The example improves
transmission phase while increasing near-end reflection error in dB.

The measured step is asymmetric. A symmetric model predicts the same
reflection at both ends. The minimum possible joint complex RMS error
for such a model is half the RMS magnitude of measured S11 minus S22.
The summary includes this floor, joint error and separate near-end
scores. It does not establish the cause of the asymmetry.
