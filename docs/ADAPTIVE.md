# Adaptive frequency sampling for PEC cutouts

For a [cutout](CUTOUT.md) with a perfect electric conductor (PEC), add an
`adaptive_sweep` object to the cutout JSON. Omit the key for a direct solve at
every requested frequency. The first-order conductor perturbation model is
unsupported in adaptive mode.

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
    "tolerance": 0.01,
    "max_samples": 65
  }
}
```

| Setting | Default | Meaning |
| --- | --- | --- |
| `initial_samples` | 5 | Integer ≥ 2. Seed indices span the requested grid, including both ends. Limited to the number of output points. |
| `tolerance` | 0.001 | Positive absolute error target in linear complex S units. |
| `max_samples` | Grid size | Integer ≥ 2. Hard limit on direct frequency solves, including seeds and validation. |

If the cap cannot cover the seeds or another required validation solve, the
sweep raises `ValueError`. Increase the cap or run a full direct sweep. Short
grids and rapidly changing responses may require every frequency.

## How validation works

Each interval uses its two direct endpoints to predict the complex matrix at
a held-out grid midpoint. Spans of eight or more index steps also get a probe
one third of the way across, rounding indices down. Interpolation weights use
actual frequencies, including on irregular grids. The error is the largest
magnitude of the complex difference over all matrix entries. This includes
phase changes and all coupling terms.

If any probe exceeds half the target, the sampler splits the interval at all
its probes and checks each child with remaining interior points. The factor
of two provides a margin. Every direct value is retained, including probes.
Remaining points use piecewise linear interpolation between neighboring direct
matrices. Shared real weights preserve reciprocity and passivity when both
endpoint networks have those properties.

## Reading the diagnostics

`emlab.adaptive.sweep(f, evaluate, settings)` returns the complex array and a
JSON-compatible diagnostics dictionary. The callback receives a zero-based
index, beginning with 0, and returns a finite, square S matrix of fixed size.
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
