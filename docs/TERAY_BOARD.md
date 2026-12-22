# Four-layer PCB measurements and simulations

These are diagnostic comparisons against the public
[TerayTech designs](https://github.com/TerayTech/microstrip_filters/tree/1ae960799e0048960539dba38e34655237a50236).
The simulations do not meet hardware acceptance criteria. The VNA reference
planes and as-built dielectric properties remain uncertain. No fitting or
measured time shifts are used.

## Reproduce

Run from the checkout root, with project requirements and `olefile==0.47`.
For the openEMS command use a separate interpreter with the same dependencies
and [openEMS 0.37.0 with CSXCAD](MAXWELL_CONTROLS.md). These runs can take
several minutes. They use pinned original files cached under `runs/teray`.

```text
python -m benchmarks.teray_board
python -m benchmarks.teray_fdtd
python -m benchmarks.teray_compare
python -m benchmarks.teray_lowpass
```

Open `runs/teray/board_comparison.html`, `board_comparison.csv` and
`lowpass.html`. Retain the corresponding JSON files for numerical checks.
The generated KiCad files are solver inputs only. All disconnected RF
regions share one label for the isolated-port API. Do not use them for
fabrication.

## 10 GHz bandpass board

The two solvers share seven RF polygons, major ground pours, three ground
planes, 304 registered through vias and four mounting holes. The drilled
mounts have 2.5 mm pads and 2.1 mm bores. All four layers were checked
against their via flashes. The Altium component count is zero. Excitation
is at the two trace ends. External coaxial launches are excluded. Ground
lettering, its clearances, small decorative flashes, solder mask and
copper surface losses are omitted.

The [fabrication note](https://github.com/TerayTech/microstrip_filters/blob/1ae960799e0048960539dba38e34655237a50236/PCB_GERBER_FAB/FAB_DOC.md)
supplies the nominal 0.254 mm RF substrate, relative permittivity 3.66 and
loss tangent 0.0037. The actual material was substituted. To approximate
the 0.8 mm overall thickness with four 35 micrometre foils we assumed two
0.203 mm lower FR-4 layers with relative permittivity 4.2 and loss tangent
0.02. Both simulations use zero-thickness PEC sheets separated by the
dielectric depths.

* The native tetrahedral mesh includes plated bore walls. The initial
  113,040 tetrahedra have 90,418 free edge unknowns. A local 0.30 mm
  refinement over the resonators raises these to 159,660 and 133,595.
  Both runs use radiation walls and single-sided sheet feeds. The 11
  measured frequencies from 9.122 through 10.921 GHz sample only a
  small part of the response. At 10.021435 GHz S21 changes from
  -28.30 to -10.71 dB. The measured S21 is -2.14 dB. The maximum
  complex change across the sweeps is 1.402. This fails mesh convergence.
* The independent openEMS grid uses PEC posts for the small vias,
  hollow mounting holes, Mur boundaries, vertical lumped feeds and
  conductivity representing dielectric loss at 10 GHz. Forward and
  reverse 0.09 mm runs produce `openems4.s2p` on 1,112 exact VNA
  samples between 5 and 15 GHz. Both runs hit 16,000 timesteps before
  the requested energy decay. The peak singular value of 1.011 is
  another reason to restrict this file to diagnostics. The 0.075 mm
  run excites port one only. No unmeasured reverse response is filled in.
* The comparison verifies the exported complex waves against the raw
  voltage and current time series. It recomputes the finer trace at
  approximately the coarse record duration to distinguish grid changes
  from changes due to record length. These are sensitivity checks.
  The different feed models, boundaries and via representations also
  affect comparisons across solvers.

The finer openEMS solve reached -50.32 dB field-energy decay at 35,232
timesteps. Its best sampled transmission was -1.070 dB at 9.175905 GHz,
8.44% below the measured peak frequency. At 10.021435 GHz the fine model
gave -19.17 dB. The peak complex S21 difference between grids at comparable
record lengths was 1.143. Extending the finer record changed S21 by at
most 0.085. The grid comparison includes a small shift in the snapped
feed positions. Reaching the time-domain stopping criterion did not
establish spatial convergence.

## Low-pass boards

The two low-pass runs reuse the assumed stack without retuning. Both
include 36 vias and four mounting holes. Their signal-plane polygons
are taken from the archived artwork and their inner and bottom planes
from rectangular flashes. We retain the published file assignments in
[VNA candidates](VNA_CANDIDATES.md). The first measured samples under
-3 dB are 4.876295 and 7.880625 GHz. On 17 native samples the first
layout rolls off later than the second in both single-feed and quasi-TEM
runs. The simulated order conflicts with the measured order. The
archive names support the published mapping, but we lack independent
serial-number or photograph evidence connecting each file to its unit.
Do not relabel the boards to minimize error. Confirm fixture, layout and
stack identity and check mesh refinement before attributing the discrepancy
to one cause.
