# Open meanders and VNA reflection

The [Antmicro Signal Integrity Test Board](https://github.com/antmicro/signal-integrity-test-board/tree/de0b5922c372481bb146cbd1d0a9f3b7e97c124a)
has two open traces with different turn spacing. The
[gerber2ems examples](https://github.com/antmicro/gerber2ems/tree/61136c9299acc6f844f48b40b02c4dbb6ff01b14/examples)
include Gerber slices, stack data and complex VNA reflection for both.
Keep the publisher files in the ignored runs directory.

```sh
git clone https://github.com/antmicro/gerber2ems.git runs/gerber2ems
git -C runs/gerber2ems checkout 61136c9299acc6f844f48b40b02c4dbb6ff01b14
python -m benchmarks.open_meanders runs/gerber2ems
```

The benchmark checks hashes before reading the two specific top copper
apertures and the dielectric below them. It rotates each trace so the near
feed lies on the minimum X face. The end is physically open inside the
domain. The Python entry point `cutout.solve(spec, open_end=True)` excites
a single static terminal on a PEC trace. Only the near feed is loaded.
The simulation assumes an unbroken return under the trace, a 0.12 mm core,
relative permittivity 4.18 and loss tangent 0.02. The lower layers, ground
stitches, mask, copper thickness, plating, surface texture and SMA body
are omitted.

Both traces are approximately 40 mm long. The tight meander is J22 and
the loose meander is J21. The Gerber slices omit the SMA signal land.
The pad variants add the 2.29 mm by 4.191 mm rectangular signal land from
each footprint in the full layout, centered at the first trace point.
This also moves the feed from the center to the outer edge of the land.
Neither variant establishes the VNA reference plane.

## Reading the comparison

Open `runs/meander_vna/report.html`. Each trace has four simulated S1P
files, model and solution JSON, and a CSV with real and imaginary values.
The coarse mesh uses three cells through the dielectric and four through
each air region. The fine mesh uses four and seven respectively, with
a smaller planar grid. Each solve uses 19 native samples selected by
taking every 32nd VNA row and retaining 0.5 through 4 GHz. No measurement
was used to tune the solver. No resampling, phase alignment, magnitude
clipping or delay correction is applied.

The score compares signed reflection magnitudes, wrapped phase error
and the absolute difference between complex reflection coefficients.
The displayed phase curves are unwrapped for readability. Several
measured samples exceed unit magnitude. The script reports these and
checks the recorded reflection against the impedance columns.
The data and models disagree substantially, even where the mesh
comparison is much closer. This experiment cannot assign that difference
to a specific solver error. To test absolute accuracy, obtain a calibrated
reference plane or fixture model, as-built dimensions and material data,
and a passive repeat measurement with uncertainty information.

Use `--backend cuda` to require a GPU or `--backend cpu` for a CPU run.
The optional `--reuse` flag trusts previous results for identical settings
and generated geometry. Omit it after changing solver code.
