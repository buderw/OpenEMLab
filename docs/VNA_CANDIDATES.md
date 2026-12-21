# Public end-to-end PCB benchmarks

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

## Four-layer filter candidates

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

## Remaining DDR evidence gap

A differential validation still needs layout-matched four-port data for
each channel and simultaneous aggressor/victim measurements for crosstalk.
[Wild River CMP-50](https://wildrivertech.com/cmp-50-channel-modeling-platform-for-high-speed-systems-up-to-50-ghz/)
offers measured structures and layout data under NDA. It is not a public
regression fixture. Keep any separately licensed or private inputs outside
the repository.
