# Channel campaigns and numerical experiments

Run from the repository root with the installed environment.

```powershell
python -m emlab campaign examples/campaign.json -o runs/campaign
python -m emlab experiment examples/corners.json -o runs/corners
python -m emlab experiment examples/yield.json -o runs/yield
python -m emlab experiment examples/dc_batch.json -o runs/dc_batch
```

## Numerical experiments

Use one of three input methods on a numeric study. The supported study names are pair, route, cascade, pair3d, cutout, timing, dc, board, pdn, solid, rails and heatnet. Keep each case small. A failed simulation stops the experiment with its case number.

* `grid` enumerates the Cartesian product of values for each numeric field.
* `table.file` uses CSV rows as cases. For example, [loads.csv](../examples/loads.csv) sets the first load current and plating thickness. Numeric fields use the study's units. A space-separated suffix such as `20 um` can convert to a compatible field unit. Supported groups cover distance, frequency, current, voltage, resistance, time, capacitance and inductance.
* `monte_carlo` uses a nonnegative seed and independent draws. Each variable supplies either low and high values or mean and sigma. The sample fraction reflects only those assumptions. The 24-draw demonstration cannot establish high production yield.

Set 2 to 256 cases, up to 16 inputs and 16 scalar metrics. Dotted paths traverse dictionaries and zero-based arrays. Each metric accepts optional min and max limits. A case passes only when every limit passes. Inspect `cases.csv` for the inputs and outputs. Set `minimize` to a metric name to return the best feasible sample. A trusted Python caller can supply an alternative scalar cost using `experiment.solve(spec, output_directory, objective=lambda r: r["loss_W"])`. No expression from study JSON runs as Python.

When the sample design allows a full-rank quadratic fit with remaining degrees of freedom, the report overlays the fit. The summary stores coefficients for a constant, standardized inputs in listed order and upper-triangular products, including squares, in row order. RMSE is in-sample. No extrapolation or uncertainty estimate is implied.

## Channel campaigns

Use `study` equal to network, pair, route, pair3d or cutout. Each named variant inherits either the base dictionary or a previously declared parent. Settings replace whole top-level fields. A changed list replaces the entire list. The report overlays insertion loss, both return losses, conversion and delay on identical frequency grids and references. Coupling paths have the same generic transmission labels as through paths.

Choose one worker by default or two local threads for independent cases. `variants.csv` records resolved settings, ancestry and identifiers. Identical studies share results. Command-line reruns using the same directory reuse completed solves in `cache` when the solver code, runtime, dependency versions, settings and referenced input bytes match. A fresh workbench submission creates a fresh job directory. Interruptions during one factorization require rerunning that solve. No intra-solve checkpoint is taken.

## Network conditioning

`python -m emlab condition examples/condition.json -o runs/condition` shows optional complex moving-average smoothing, sample-by-sample singular value clipping and a windowed discrete impulse check. The odd window uses nearest endpoint extension and preserves the input DC sample. Long delay and sharp resonances can make smoothing misleading. Use raw data for comparison.

The impulse check requires at least 17 uniform samples including real DC. It uses a raised-cosine taper and treats wrapped time below minus two samples as early energy. Inspect the reported worst matrix entry. Finite bandwidth and wrapped late reflections can look like a noncausal response. For a continuous rational model, see [macromodel fitting](MACROMODEL.md).
