# PCB experiment history

Run `python -m benchmarks.history` from the repository root. Open
`runs/history/index.html` locally. The page runs offline. Its two CSV
links need the neighboring CSV files. The [initial snapshot](PCB_HISTORY.csv)
preserves metrics for 30 public PCB results in version control. It does
not contain the raw measurements.

## Scope and persistence

The dashboard covers the AISLER fixture, de-embedded line and matching
section, the Teray bandpass and low-pass boards, forward openEMS sweep
and reduced resonator experiments. It does not scan arbitrary projects,
private boards, or every historical OpenEMLab command. The first 26
records were reconstructed from available artifacts. Overwritten runs
without surviving evidence cannot be recovered. Sequence numbers are
local import order, not execution dates.

* `history.sqlite` keeps compressed result evidence and comparison records.
  Back this file up outside the runs directory before cleaning it. The
  database and interactive page stay local and are ignored by Git.
* `iterations.csv` includes one row per snapshot. A hash of the result
  and metadata prevents duplicate imports. Replacing a result with a
  changed file retains its predecessor. The original benchmark commands
  refresh the dashboard on completion. Identical uninstrumented outputs
  count once. Backfill means the artifact has no separately captured
  execution manifest.
* `mesh_passes.csv` contains the available XY and Z passes from the
  adaptive runs. These include repeated starting meshes and shared early
  passes. They are not 40 independent hardware comparisons.
* Each sensitivity run writes a unique directory under
  `runs/teray/experiments`. Its manifest records the machine UTC clock,
  elapsed solve and output time, Git revision, source hashes, input settings,
  reference and baseline hashes, outcome and output digest. Failed attempts
  keep their error. A process interruption can leave a running manifest.
  A Git revision identifies the checkout base. Source hashes also capture
  changes made before a commit.

The chart groups runs by fixture, exact frequency grid and VNA checksum.
The magnitude metric is the 95th percentile of absolute S21 dB differences
over all shared samples. The phase metric uses wrapped complex ratios.
The S11 metric is complex RMS error. Deep nulls can dominate the full-band
numbers. Results without matching reference planes do not receive scores.
The measured fixture and board-edge comparisons still have the limitations
described in [the validation notes](TERAY_BOARD.md).

## Four-layer sensitivity study

First generate the refined reference with `python -m benchmarks.teray_board`.
Then run any of the following commands in the project environment.

```text
python -m benchmarks.teray_sensitivity repeat
python -m benchmarks.teray_sensitivity lower
python -m benchmarks.teray_sensitivity higher
python -m benchmarks.teray_sensitivity ports
```

The three variations and the repeat use the same 159,660 tetrahedra and
11 VNA frequencies. The dielectric tests change only the RF layer Dk.
The port test retains Dk 3.66 and switches to the quasi-TEM feed.

| Case | S21 at 10.021435 GHz (dB) | Full-grid p95 error (dB) | Peak complex S change from baseline |
| --- | ---: | ---: | ---: |
| Refined baseline | -10.71 | 14.52 | 0 |
| Repeat | -10.71 | 14.52 | 0 |
| Dk 3.477 | -6.37 | 13.29 | 0.494 |
| Dk 3.843 | -15.15 | 14.83 | 0.494 |
| Quasi-TEM ports | -10.73 | 14.28 | 0.093 |

The measurement at that sample was -2.14 dB. The selected 5% perturbation
is a sensitivity probe, not a laminate tolerance or fitted Dk. The earlier
mesh change shifted complex S by up to 1.402. Establish convergence before
drawing material conclusions. The full-grid metric includes only these 11
samples and cannot establish the continuous passband peak.
