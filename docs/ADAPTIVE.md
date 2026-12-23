# Adaptive frequency sampling for cutouts

For a [cutout](CUTOUT.md) with PEC or first-order conductor loss, add an
`adaptive_sweep` object to the cutout JSON. Omit the key to evaluate the field system at
every requested frequency. With `conductor="perturbation"`, the corrected and
smooth-copper networks share direct solves. The largest error across both
networks drives refinement. Loss fractions use linear interpolation in frequency.

For example, replace the `frequency_hz` entry in a copy of
[the straight coupon](../examples/cutout.json) with the following fields.
The output still contains all 101 frequencies.

```json
{
  "start_hz": 1000000000,
  "stop_hz": 5000000000,
  "points": 101,
  "adaptive_sweep": {
    "initial_samples": 5,
    "interpolation": "cubic",
    "workers": 2,
    "tolerance": 0.01,
    "max_samples": 65
  }
}
```

| Setting | Default | Meaning |
| --- | --- | --- |
| `interpolation` | linear | Choose `linear`, `phase`, `cubic` or `aaa`. |
| `workers` | 1 | Use 1–8 CPU workers for seeds and each batch of probes. Inherits top-level `frequency_workers` when omitted. |
| `initial_samples` | 5 | Integer ≥ 2. Seed indices span the requested grid, including both ends. Limited to the number of output points. |
| `tolerance` | 0.001 | Positive absolute error target in linear complex S units. |
| `max_samples` | Grid size | Integer ≥ 2. Hard limit on direct frequency solves, including seeds and validation. |

If the cap cannot cover the seeds or another required validation solve, the
sweep raises `ValueError`. Increase the cap or run a full direct sweep. Short
grids and rapidly changing responses may require every frequency.

## How validation works

Each batch predicts held-out probes before adding any of their results.
Intervals use a midpoint and, from eight index steps, a probe at one third.
For cubic and AAA spans of 16 steps or more, probes sit near the two thirds divisions
with an extra index offset on the second probe to reduce periodic aliasing. Interpolation weights use
actual frequencies, including on irregular grids. The error is the largest
magnitude of the complex difference over all matrix entries. This includes
phase changes and all coupling terms.

If any probe exceeds half the target, the sampler splits the interval at all
its probes and checks each child with remaining interior points. The factor
of two provides a margin. Every direct value is retained, including probes.
The default linear interpolation uses convex combinations of complex matrices
and preserves reciprocity and passivity for reciprocal, passive endpoints.
Phase mode interpolates magnitude and unwrapped phase linearly and falls back
to complex interpolation beside nulls. Cubic mode uses global splines with four
or more knots and a complex spline for entries containing nulls. Both polar
methods can violate passivity. Check the exported network and sample densely
enough to resolve phase wraps. Recheck important features with direct solves.

### Rational interpolation

`aaa` (alias `rational`) greedily selects up to 24 support frequencies and
fits a common barycentric denominator across the matrix and any smooth
control. Near denominator cancellation the predictor uses local complex
linear interpolation. It clips singular values above unity at predicted
points, leaving direct data unchanged. This enforces contraction at the
interpolated grid points only. It gives no continuous passivity or stability
certificate. Use dense independent checks around resonances.

## Reading the diagnostics

`emlab.adaptive.sweep(f, evaluate, settings)` returns the complex array and a
JSON-compatible diagnostics dictionary. The callback receives a zero-based
index (possibly concurrently and out of order) and returns a finite, square S matrix of fixed size.
`direct_indices` and `direct_frequency_hz` are sorted in grid order.
`direct_samples` counts distinct solves and `interpolated_samples` counts the
remaining output rows. Each entry in `checks` records the endpoint indices,
probe indices, corresponding errors before refinement and the refinement decision.
`max_observed_error` includes rejected predictions. `max_accepted_error` covers
only accepted intervals containing interpolated output and defaults to zero
when all rows were solved directly.

**The checks bound observed discrepancies only.** Narrow resonances and rapid
phase rotations can fall between probes. Absolute S error can translate into
large relative errors in weak crosstalk or deep nulls. Compare against an
independent dense direct sweep before relying on delay, peaks or threshold
crossings. Check mesh convergence separately.

## Reusing field solutions

Set `factorization: "recycled"` with one worker. The solver builds an
orthonormal basis from previously accepted direct field solutions. On
sweeps longer than six frequencies it visits a spread of grid indices
first. With adaptive sampling, the adaptive algorithm chooses the order.
Output stays in increasing frequency order.

The solver projects each new Maxwell system onto the basis, reconstructs
the full fields and checks every driven terminal against the full sparse
system. A trial needs a relative residual below 1e-8, reciprocity error
below 1e-8 and spectral norm at most 1.000001 before surface loss. Failed
trials trigger a direct solve and basis update. The basis restarts when
adding another block would exceed 96 columns.

Inspect `recycling.direct_indices` and `recycling.reused_indices` for
zero-based indices in evaluation order. With adaptive interpolation some
frequencies belong to neither list. Dense projections and extra memory
can outweigh saved factorizations, especially for many ports. A small
residual does not bound the field error near poles. Compare against
`auto` at critical frequencies.

Run `python -m benchmarks.recycle` and inspect
`runs/recycle_benchmark/report.html` for time, residual and worst complex
difference across all S entries on two synthetic fixtures.
