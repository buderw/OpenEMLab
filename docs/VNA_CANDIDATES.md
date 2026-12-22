# Public end-to-end PCB benchmarks

See [Maxwell controls](MAXWELL_CONTROLS.md) for independent checks and vertical refinement results.

## Six-layer SMA fixture

[Tobias Ammann's multilayer transition](https://github.com/toammann/Multilayer_SMA2Microstrip/tree/19d701d566c2d2f8c60e4a5d2521bdf397da3b0a)
includes KiCad layout, FreeCAD dimensions, connector model, simulated
single launch and measured two-launch board. The raw Keysight N5242B file
is the comparison target. The reference planes are at the two SMA ports.
There are 142 via records in the KiCad layout. The top trace runs over
a clearance on In1.Cu with the return on In2.Cu.

Run `python -m benchmarks.aisler_vna` from the repository root. This fetches
missing inputs at pinned revisions into `runs/aisler` and checks SHA-256.
Open `report.html` and `line_control/report.html` there. The raw input
files and generated responses stay local.

The hybrid model connects a published simulated openEMS launch, an
OpenEMLab isolated microstrip section, and the reversed simulated launch.
The connector response is referenced to the compensation pad edge. The
28.9 mm line includes the ends of the custom pads outside those planes.
The explicit KiCad segment alone spans only 25.5 mm. We use the author's
nominal launch-model materials and fill the cleared inner copper layer
with prepreg. The trace approximation omits coplanar returns, mask, via
fences and copper texture. No measurements enter the hybrid prediction.
The raw Keysight sweep has 2,650 points from 10 MHz to 26.5 GHz. Comparison
uses the 133 exact shared samples from 150 MHz to 19.95 GHz. No interpolation,
smoothing or fitted time shift is applied.

A [second project by the same author](https://github.com/toammann/OpenEMS_MultiTermDebyeExperiments/tree/a780d7b5ca3e4cbd612e9431409bc943a47c2e53)
provides a de-embedded line measurement and a different nominal core loss
tangent. We use its geometry script's 52.4 minus 28.9 mm and 0.02 core
loss tangent. The driver comment inconsistently says 54.2 mm while
reporting the same 23.5 mm difference. This related control uses all
2,000 points from 10 MHz through 20 GHz. It shares the fixture family.

| Observed error | Hybrid fixture | De-embedded line | SI-1 target |
| --- | ---: | ---: | ---: |
| S21 magnitude p95 (dB) | 1.164 | 0.715 | 0.50 |
| S21 magnitude peak (dB) | 1.238 | 0.742 | 1.00 |
| S21 phase p95 (degrees) | 17.20 | 30.36 | 5 |
| S21 phase-slope bias (ps) | 2.46 | 4.36 | 2 |
| S11 complex RMS | 0.105 | 0.025 | 0.05 |

The solver currently misses the targets. The two tests have different
material assumptions, reference planes and frequency samples. Do not
subtract their errors to estimate launch error. The fixture tests the
assembled SMA-to-SMA path. It cannot qualify native 3D connector meshing
or coupling among independent data vias. Retain this unfitted baseline
when investigating the ground clearance, actual finish and line dispersion.

### Trace sensitivity and native matching section

Run `python -c "from benchmarks.aisler_vna import sensitivity; sensitivity()"`
to regenerate the baseline and two variants in `runs/aisler`. The table
shows 95th-percentile errors with no fitting.

| Model | Line magnitude (dB) | Line phase (degrees) | Fixture magnitude (dB) | Fixture phase (degrees) |
| --- | ---: | ---: | ---: | ---: |
| Static | 0.715 | 30.36 | 1.164 | 17.20 |
| Complex Kirschning dispersion | 0.694 | 13.35 | 1.100 | 37.22 |
| Dispersion and coplanar returns | 0.701 | 17.12 | 1.106 | 32.61 |

The phase improvement on the isolated line does not carry over to the
assembled fixture. Keep the static baseline. The optional pair input
`ground_clearance_mm` leaves a slot of this width on both sides of each
trace. It requires room for a central grounded rail and two outer rails.
The FEM includes rail surface current with plane roughness by default.
Use `face_roughness.rail` to override it. The rails are continuously
grounded. The dispersion formula assumes an isolated microstrip, so its
use with rails is exploratory.

Run `python -m benchmarks.aisler_matching` to extract the KiCad RF pad
polygon and solve its neck and compensation section between x = 9.201
and 11.2 mm. This checks ground fill on the first three layers and
models the cleared inner foil as prepreg. Output goes to
`runs/aisler/matching_*.s2p`. Across five frequencies the largest complex
S change increased from 0.0146 to 0.0293 on successive refinements.
The volume mesh is still sensitive. These ports exclude the coax, solder
pad, plated slots and lateral grounds. Do not substitute this partial
section for the complete launch or cascade it with the overlapping model.

## Four-layer filter candidates

See [four-layer simulations and measurement comparisons](TERAY_BOARD.md) for the full board runs and unresolved discrepancies.

Run `python -m benchmarks.teray_vna` to fetch and verify the pinned
files, check the four copper layers and plot all four measured S-parameters
in `runs/teray/report.html`. This step does not simulate the filters.

[TerayTech microstrip filters](https://github.com/TerayTech/microstrip_filters/tree/1ae960799e0048960539dba38e34655237a50236)
pairs Altium PCB documents and fabrication archives with raw 50 ohm
Keysight E5080B two-port sweeps. Each measured file contains 2,001 points
from 10 MHz through 18 GHz. The mapping below follows the publisher and
the board names in each archive. The 22 GHz filter has no matching sweep.

| Layout | Archive | Measured data |
| --- | --- | --- |
| 10GHz_BPF.PcbDoc | GERBER_10GHz_BPF.zip | 10GBPF.s2p |
| FILTERS.PcbDoc | GERBER_5G_LPF.zip | LPF1.s2p |
| FILTERS2.PcbDoc | GERBER_8G_LPF.zip | LPF2.s2p |

The 10 GHz board is the strongest return-path stress test here. Its
Altium Vias6 header reports 304 vias. The raw S21 maximum is -2.14 dB
at 10.021 GHz. There are several uncertainties to resolve before treating
this as an absolute loss reference.

* The [fabrication note](https://github.com/TerayTech/microstrip_filters/blob/1ae960799e0048960539dba38e34655237a50236/PCB_GERBER_FAB/FAB_DOC.md)
  describes an approximate stack and substitute laminate with lower
  dissipation factor. The nominal 0.0037 value is not an as-built measurement.
* The Altium Board6 legacy dielectric entries differ from the fabrication note.
  Confirm the actual laminate, thickness and finish before assigning material
  accuracy. The archives have drill drawings but no separate Excellon file
  was found. Recover drills from the native board and check the layer artwork.
* The VNA headers show two-port correction. Verify the connector reference
  planes and model both launches before reporting calibrated phase accuracy.

### Native field screening

Install the optional reader with `python -m pip install olefile==0.47`
and run `python -m benchmarks.teray_filter`. The decoder is specific to
the checksummed 10 GHz Altium document and its metric Gerbers. Each of
304 through drills (0.3048 mm bore, 0.508 mm pad) matches a unique pad
flash on all four layers after translation. See `runs/teray/drills.csv`.

The script extracts seven top copper regions into a reduced two-layer
coupon. It uses a nominal 0.254 mm substrate, solid first reference plane,
PEC sheets and radiation sidewalls. The mesh excludes the launches,
via fence and lateral grounds. The two terminals are physically separate.
For this topology `cutout.solve(spec, bus=True)` accepts one signal with
`dc_isolated_ports=True` and requires separate input and output conductors
and a shared return. The default still requires continuity.

See `runs/teray/mesh.html` and the two `screen_*` directories. At
10.021435 GHz the coarse and finer meshes gave S21 of -4.92 and -12.33 dB.
The meshes are unconverged. The five samples cannot locate a passband
peak. Resolve the coupling gaps and substrate thickness with further
refinement before extending the sweep or scoring against the VNA.

### Adaptive Maxwell mesh study

Run `python -m benchmarks.teray_adaptive` with the optional reader installed.
It rebuilds the two starting meshes, compares all four complex S terms
at five discrete frequencies and saves `runs/teray/adaptive.html`. Each
screen directory contains `adaptive.s2p` and a separate `vertical.s2p`.

For other extruded cutouts, add this object to a serial discrete sweep.

```json
{
  "adaptive_mesh": {
    "passes": 7,
    "fraction": 0.5,
    "tolerance": 0.01,
    "vertical_check": true
  }
}
```

The solver scores jumps in tangential curl E and normal dielectric flux
at internal face centers. It excludes PEC faces where surface currents
or charges are physical. It normalizes each frequency and excitation
separately, accumulates scores through the stack and marks the smallest
set of planar triangles covering the selected fraction. Shared edges
are bisected conformingly. This heuristic draws on
[edge element residual estimators](https://www.math.uci.edu/~chenlong/Papers/AEFEMMaxwell.pdf).
It does not bound S-parameter error. [Palace](https://awslabs.github.io/palace/dev/guide/model/)
uses a different flux recovery approach.

The `stable` flag covers XY only. It requires two consecutive passes
within the absolute complex S tolerance. The optional vertical check
keeps the final XY mesh, doubles the requested air and dielectric
subdivisions, and records a separate result without replacing the
primary sweep. Both solves respect the configured mesh limits. Inspect
both checks and repeat from a different starting grid before acceptance.

At 10.021435 GHz the two starts gave the following S21 values. The
last column uses the maximum absolute complex difference across all
ports and all five samples.

| Mesh stage | 0.95 mm start (dB) | 0.75 mm start (dB) | Max difference |
| --- | ---: | ---: | ---: |
| Initial | -4.92 | -12.33 | 1.505 |
| Seven XY passes | -3.41 | -4.13 | 0.391 |
| Same XY, doubled vertical subdivisions | -2.85 | -3.06 | 0.377 |

Neither XY run passed. The vertical changes were 0.964 and 1.075,
respectively, well above 0.01. The center sample alone would conceal
substantial sensitivity elsewhere. Keep this case out of hardware
acceptance until the field solution and launch planes are verified.

## Remaining DDR evidence gap

A differential validation still needs layout-matched four-port data for
each channel and simultaneous aggressor/victim measurements for crosstalk.
[Wild River CMP-50](https://wildrivertech.com/cmp-50-channel-modeling-platform-for-high-speed-systems-up-to-50-ghz/)
offers measured structures and layout data under NDA. It is not a public
regression fixture. Keep any separately licensed or private inputs outside
the repository.
