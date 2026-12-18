# Correlation with measured PCBs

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
A uniform mismatched line represents the step. Fringing at each change
in width is omitted.

The optional `fit_band_hz` minimizes the real and imaginary propagation
constant residuals, each normalized by the corresponding measured vector
norm. Only calibration-line data from 0.5–3 GHz enters the fit. The stepped
trace stays separate. The resulting Dk and loss tangent are effective
parameters for this assumed geometry. Do not transfer them to a laminate
database. Review upper-band errors independently and inspect the remaining
attenuation discrepancy.

## Differential backplane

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
   phase difference estimates the delay mismatch. No delay correction is
   applied to the reported scores.

With your own files, use identical launches and a shared, dense frequency
grid starting near DC. Specify one-based near+, near−, far+, far− port
numbers. A positive incremental length and an approximate effective
permittivity are required. Closely spaced roots, very weak transmission,
mode conversion, branch ambiguity and differences in launches can spoil
the extraction. Repeat with another length combination. The two-length
method is experimental and carries no standards compliance claim.
