# Automated search and review

Activate the project environment and run these commands from the repository root. The demo recreates the supplied synthetic reports, including the saved channels referenced by the review example. It runs without opening a window.

```powershell
python -m emlab.demo
python -m emlab optimize examples/optimize.json -o runs/optimize
python -m emlab optimize examples/boardsearch.json -o runs/boardsearch
python -m emlab escalate examples/escalate.json -o runs/escalate
python -m emlab review examples/review.json -o runs/review
```

## Choose a design under constraints

The [signal example](../examples/optimize.json) shares width and gap across two dielectric corners. The [board example](../examples/boardsearch.json) passes the same thickness to a modal plate model and a cooling and bending model. It changes air pressure independently. The mechanical models have different support and loading assumptions. Their shared inputs and joint limits enable a design screen without transferring stresses between solvers.

1. Define each named study using a solver name and a complete base input. Use numeric leaves as parameters. Supported solvers are listed in `experiment.evaluate`.
2. Bind each variable to one or more paths such as `LowDk.width_mm`. Choose finite candidate values in the same units across every bound input. A unit suffix on the variable name enables the experiment unit converter.
3. Select numeric result paths in `metrics`. Add minimum or maximum bounds and choose one metric to minimize. Missing metrics stop the study.
4. Select a budget of 2 to 128 simulations per study. The full candidate grid may contain up to 20,000 designs. The default initial sample count is twice the number of variables plus one, capped by the budget.

The solver starts near the center and chooses widely separated initial samples. It fits independent standardized Gaussian processes with a common Matérn 3/2 kernel. After finding a feasible design it weights expected improvement by predicted constraint satisfaction. Before that point it prioritizes likely feasibility. Ties on a flat acquisition function favor uncertainty. These are heuristics. Correlated responses can make the combined feasibility estimate inaccurate.

The winner always comes from a completed evaluation. `selected.json` contains the winning input per study, or an empty object when no feasible case was found. `cases.csv` lists evaluated designs. `solver.jsonl` records individual calls, elapsed times and warnings. The forecast RMSE compares predictions made before each adaptive evaluation against the subsequent solve. The search can miss a better design elsewhere in the grid. Confirm promising settings with independent meshes and manufacturing tolerances.

## Escalate layout findings

[The escalation example](../examples/escalate.json) runs physical rules, selects findings involving either member of a pair, and extracts that channel when a listed rule fires. Set `on_rules` to an empty list for an unconditional simulation. A skipped pair has no electrical verdict. Passing a channel limit leaves geometry findings open. Each result lists zero-based finding indices, measured values and signed margins. Negative margin indicates a failure.

Choose `route` for a compatible uniform pair or `autopair` for a routed window with local full-wave sections. The optional protocol profile inherits line rate and modulation from the serial library. The sweep contains the requested number of samples per Nyquist interval, starting above DC and including Nyquist. For hybrid windows the requested mesh pitch is capped by the shortest estimated dielectric wavelength divided by the requested cells per wavelength. Supply a conservative maximum permittivity and independently verify convergence. This profile sets sampling and resolution. The user supplies electrical limits and retains responsibility for protocol interpretation.

## Compare and export results

The [review example](../examples/review.json) reads named JSON summaries and uses the first run as reference. Select numeric metrics by dotted path. Limits include absolute minimum and maximum values and the maximum permitted absolute change from baseline. Use matching definitions, ports, frequency ranges and units across all runs. The report cannot establish experimental equivalence.

Select any combination of `measurements`, `changes` and `warnings` for native Word tables. The generated `review.docx` contains no macros. `review.csv` lists checks. `review.sqlite` includes run names, input hashes, measurements, warning records and a view for failed checks. Each run builds a fresh snapshot. Use a different output directory to preserve a previous review.

```sql
SELECT run, metric, value, delta FROM violations ORDER BY run, metric
```

Every CLI study writes `events.jsonl` after input validation. Use `--log-level warning` to keep warnings and errors or `--log-contains mesh` to filter by message text. The filters affect the event file only. Validation errors before logging begins appear on the console.

## Inspect waveforms

On standard report charts, move the pointer for linked sample readouts. Click twice on the same chart to pin markers A and B. The report shows horizontal and vertical differences, interval peak-to-peak swing and sample RMS for every plotted line. A third click starts a new interval. RMS uses equal weight per sample. For uneven time spacing, use the integrated RMS in the [golden waveform workflow](COUPLED_STUDIES.md).
