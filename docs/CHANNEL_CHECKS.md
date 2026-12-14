# Channel checks

Use these commands from the project root after generating the example library.

```powershell
python -m emlab compare examples/compare.json -o runs/compare
python -m emlab compare examples/refine.json -o runs/refine
python -m emlab deembed examples/deembed.json --rate 6400 -o runs/deembed
```

## Comparing field runs and external data

Use two to eight studies, including an optional [cutout](CUTOUT.md), its mesh variants, and optional [Touchstone](TOUCHSTONE.md) files. The cutout is the baseline when present. Otherwise the first file is the baseline. Use identical sample frequencies, the same physical polarity and the same reference planes. The comparison renormalizes files to the cutout reference or the top-level `z0_ohm` (default 50 Ω) for file-only runs. Data are never interpolated here.

This file-only example reverses the two far-end ports deliberately. Insertion loss stays the same and the 180° phase reversal fails the comparison.

```json
{
  "references": [
    {"name":"Correct","file":"examples/multiport.s8p","order":[1,3,5,7]},
    {"name":"Reversed","file":"examples/multiport.s8p","order":[1,3,7,5]}
  ]
}
```

For a measured reference, add its entry under `references` in [compare.json](../examples/compare.json) and choose a cutout frequency grid matching the file. Every row of `comparison.csv` compares one frequency against the baseline. The summary gives the largest differences and frequencies at which they occur. The numerical screening criteria are as follows.

| Quantity | Limit |
|---|---|
| Forward differential insertion loss change | 0.1 dB |
| Larger of the near and far absolute complex reflection differences | 0.01 |
| Shortest phase difference of Sdd21 | 2° |
| Forward loss in either input | Below 60 dB to avoid nulls |

The comparison also records the maximum absolute complex difference over the full mixed-mode matrix, absolute Scd21 difference and group delay change. Those three metrics do not gate the result. Inspect sampling density and passivity warnings separately. For field runs the metadata include elapsed seconds, tetrahedra, free edges and peak sparse factor nonzeros as a fill indicator.

In the straight fixture over 3.1–3.3 GHz, the maximum complex reflection changes were 0.0351 for XY pitch, 0.0058 for dielectric subdivision and 0.0485 for air height. Only the subdivision check met all the targets. Treat the reflection as sensitive to discretization and enclosure.

## Automatic lateral refinement

[refine.json](../examples/refine.json) multiplies XY pitch by 0.82 for up to three refinements. Choose a factor from 0.5 up to but excluding 1 and two to seven steps. Each step compares adjacent grids. Two consecutive passes with increasing free edge counts are required for `refinement.stable_xy`. The general comparison table still uses the first grid as baseline. The supplied example exhausts its steps without reaching stability. This experiment controls only lateral pitch. Check height, domain, ports, conductor loss and independent data separately. Existing [mesh size limits](CUTOUT.md) apply at every step. Use manual variants instead of automatic steps to vary other parameters.

## Removing characterized fixtures

[deembed.json](../examples/deembed.json) takes a measured or simulated channel and a known left fixture. Add a `right` object of the same form to remove the far fixture. Either fixture may be omitted. Describe **all** files from left to right, with the right fixture's near ports facing the device under test. Use `order` inside each file object for nonstandard port order. Each reference must describe the physical fixtures at matching planes on the same frequency grid.

For the four exterior unit drives, subtract direct fixture reflection from the measured matrix. Solve the reverse fixture transmission system for reflected waves at the device. Add the internally reflected contribution to the forward drives to recover incident waves. The device matrix maps these incident waves to the reflected waves. This retains cross-coupling and internal reflections. Poorly conditioned or nearly opaque launches can magnify noise. The solver rejects either inversion if its condition number or largest inverse singular value exceeds one million.

The example recovers a short fanout and 8 ps leg skew from the synthetic cascade. Tests use distinct nonsymmetric fixtures on either or both sides. The fixture data must be supplied independently. This procedure does not determine calibration error boxes from TRL standards. No hardware correlation has been performed.
