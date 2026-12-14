# Eye masks and statistical timing

Run the [example](../examples/eye.json) after generating the demonstration library. It uses the four-port network in `runs/strobe/channel.s4p`.

```powershell
python -m emlab timing examples/eye.json -o runs/eye
```

The two synthetic data paths share the same 6400 MT/s rate and channel. DQ1 has an extra 35 ps of delay. DQ0 clears the configured mask, with about 4.76 ps of left slack. DQ1 violates the mask for 64 of the 127 bits. The model estimates sampled BER near 1.2 × 10⁻¹⁰ and 0.0094 respectively. These numbers depend on the selected noise, jitter, pattern and sampling resolution. They have no device or compliance validation.

## Asymmetric slew

The top-level `rise_ps` supplies the transmitter's Gaussian 10–90% rise time. Set `fall_ps` inside an individual strobe, data or aggressor path for a different 90–10% fall time. It defaults to the rise time. The model separates rising and falling increments of the periodic NRZ waveform, applies independent centered Gaussian filtering and reconstructs the waveform with the original DC mean. The loaded channel remains linear. The input does not describe nonlinear IBIS drive, threshold-dependent slew or dynamic termination.

## Deterministic aperture

Add `"eye_mask":{"left_ps":-30,"right_ps":27,"low":-0.3,"high":0.3}` to a [timing](TIMING.md) study. Left and right specify signed offsets relative to each pin's actual sample after training and deskew. The interval must include zero and lie within ±1 UI. Levels use the normalized receiver scale. All expected high bits must stay strictly above high and all low bits strictly below low throughout this interval. Touching a boundary fails.

The test checks all PRBS bits, including traces omitted from the plot. It uses the piecewise linear eye samples and includes interpolated mask endpoints. Each data row records the failing bit count, worst bit index starting at zero and smallest signed vertical clearance. A passing mask also reports how much farther each side can extend before first contact. If no contact occurs within the simulated span, the corresponding clipped flag marks a lower bound. A failed aperture has no positive timing slack report.

## Statistical estimate

Add `"statistics":{"noise_rms":0.12,"jitter_rms_ps":5,"target_ber":1e-6}`. Voltage noise is positive RMS on the same normalized scale. Jitter is independent Gaussian sampling displacement relative to the data, from zero to UI/16 RMS. The target ranges from 10⁻¹² to 0.1. The deterministic `uncertainty_ps` budget is separate and does not contribute Gaussian variance. Mask and BER checks have independent pass flags and do not change the training objective.

At decision level v, the conditional error for a high bit with mean y and voltage noise σ equals Φ((v − y)/σ). For a low bit it equals Φ((y − v)/σ). Φ is the standard normal CDF. Average over the actual PRBS pattern, then integrate sampled phase shifts with Gaussian probability masses between adjacent time midpoints. The finite eye extends to ±1 UI. All evaluated center phases are within ±0.5 UI, so at least eight RMS jitter widths fit on either side. The jitter weights are normalized over this window.

`eyes.json` stores `statistics.ber` as 41 threshold rows from −1 to +1 in steps of 0.05, each with up to 65 phase samples. The contours bound the contiguous accepted interval around zero decision level. A closed point uses zero for both boundaries and `contour_open=false`. The zero-threshold bathtub curve uses log10 BER with a display floor of −15. The summary reports the zero-phase, zero-threshold estimate and the best sampled phase and threshold for each data pin.

Low probabilities represent extrapolated Gaussian tails over a finite pattern. Floating-point underflow may return zero. Repeat with a longer pattern and finer `samples_per_ui`, especially when jitter is smaller than the time grid. Include board and device uncertainty before drawing design conclusions. See the [checks](../tests/test_eye.py) against analytic Gaussian tails, a jittered linear ramp, asymmetric transitions and interpolated mask edges.
