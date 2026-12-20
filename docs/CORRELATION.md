# Differential channel correlation

Run the [synthetic holdout](../examples/correlation.json) from the project root.

```sh
python -m emlab correlation examples/correlation.json -o runs/correlation
```

The synthetic reference has constant forward magnitude 0.80 and delay 85 ps. Its companion has magnitude 0.79 and delay 87 ps. The 11-point and 9-point grids produce a 2 ps delay error and about 0.109 dB additional loss. These files test the method only. No hardware measurement is included.

## Prepare a study

1. Choose the measurement band in Hz and the peak error limits before tuning the solver. Provide an independent upper bound on the absolute group delay in ps. Include the entire path between reference planes.
2. Supply a case for each lane. Reference and simulation each require a Touchstone file and four distinct one-based ports in near positive, near negative, far positive, far negative order. Other ports are matched at their original references. Selected ports are renormalized to the common real single-ended z0_ohm, default 50.
3. Use kind measurement for physical data or synthetic for analytical fixtures. Set role to development for tuning and holdout for independent evaluation. Record a stable coupon ID, model revision, source, stackup and reference planes. Include calibration, fixture removal, material characterization and instrument settings in the provenance. Keep private paths and records in protected storage.
4. Specify at least one holdout. The same physical coupon ID or byte-identical reference file cannot appear in both roles. Multiple lanes on one coupon must share a role. Hashes identify exact files only. Renaming a coupon, re-exporting a file or fitting against holdout data can defeat separation. Independence and provenance require human verification.

## Interpret the report

Both inputs must span the full band. The solver keeps all in-band samples from both files plus exact band boundaries. It uses linear magnitude and unwrapped phase for SDD21 and interpolates real and imaginary parts of the other terms. No bulk delay, amplitude or phase offset is fitted. Reflection interpolation across sparse samples may attenuate fast phase rotation. Increase sampling density and check stability before accepting results.

Every native spacing times the maximum delay in seconds must be less than one half. The solver also checks observed phase slopes and rejects through magnitude below -60 dB in the bracketing samples. Wrapped points alone cannot prove freedom from aliasing. The delay bound must be justified independently.

The four S-parameter errors are absolute complex differences in linear units for forward differential transmission, both differential reflections and forward differential-to-common conversion. Additional signed errors are simulated minus reference insertion loss in dB, shortest-arc phase in degrees and group delay in ps. Group delay uses the negative native unwrapped phase slope divided by two pi on each interval. Each CSV row gives delay up to delay_stop_hz, leaving the final delay entry blank. The CSV also contains complex samples and both input delays.

Peak absolute errors determine pass or fail. Negative slack indicates failure. RMS errors are bandwidth weighted using trapezoidal integration for point samples and interval widths for delay. The aggregate within_targets flag tests all holdouts including synthetic cases and excludes development cases. Check measured_holdouts and individual scores before interpreting this flag. Reported agreement cannot establish performance outside the measured band or beyond measurement uncertainty.

For an exact same-grid comparison or solver refinement campaign use [channel checks](CHANNEL_CHECKS.md). See [regression tests](../tests/test_correlation.py) for analytical comparisons and rejection cases.

## Workbench

Open **Measurement correlation** and run the preset with both file selectors empty to check the synthetic example. For a single independent comparison select both networks, enter their port maps and band, and replace the example identifiers and provenance. Choose measurement only for measured reference data. Review the limits, role and common impedance in **Study JSON** before confirming the provenance checkbox. Changing a network or case field clears that confirmation. Multi-case runs use project paths in Study JSON.

Read the acceptance table first. Negative margin means the peak exceeds the configured limit. The paired curves show reference and simulation magnitudes and group delay. Inspect the error plots for narrow peaks, especially when magnitudes overlap but phase differs. The 32 MiB request limit includes base64 encoding overhead. Use project paths for larger networks. The Files menu includes the comparison CSV and uploaded files. Keep the job directory private.
