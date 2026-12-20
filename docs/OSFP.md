# Eight-pair channel and Ansys comparison

For other lane counts, see [variable-count channels](CHANNELS.md).

Use one 32-port network to retain reflections, mode conversion and coupling
between lanes as each PCB, launch and connector section is joined. This is
an engineering comparison workflow. It includes no vendor OSFP model or
compliance limits.

## Try it offline

Run from the project root. File paths in job JSON resolve from that directory.

```powershell
.\.venv\Scripts\python.exe -m emlab osfp examples/osfp.json -o runs/check-eight
```

The [example](../examples/osfp.json) solves 45 mm of parallel traces on a
[synthetic KiCad board](../examples/eight.kicad_pcb), then adds a **synthetic
delay and capacitance network**. The assumed rate is 53.125 GBd, giving
26.5625 GHz Nyquist. Supply the actual symbol rate in GBd. The 320-point
grid includes Nyquist. The sample's worst lane has about 3.62 dB insertion
loss there. This is a reproducibility check only.

In the local workbench select **Eight pairs to a connector**. The board,
connector and independent reference uploads override the corresponding JSON
settings. Edit the net names, planes, sweep and materials before running.
For large files put the data under `runs/` and reference paths in JSON
to avoid the 32 MiB request limit.

## Build a real study

Start with the example and replace **every** synthetic input. Keep the
sections in physical order from transmitter to receiver.

* **kicad** uses eight [P,N] net pairs in physical order. Inspect the extracted
  coordinates. The [KiCad extractor](ROUTEBANK.md) requires equal, parallel,
  uniformly spaced traces and continuous reference copper. It rejects
  arbitrary escape routing. Keep pad, via and bend models separate.
* **bundle** uses a [uniform cross section](BUNDLE.md) supplied directly.
  Replace the entire board section with e.g.
  `{"type":"bundle","width_mm":0.16,"gap_mm":0.18,"pair_gap_mm":0.36,"height_mm":0.1,"thickness_mm":0.018,"length_mm":45,"er":3.65,"tan_delta":0.008,"cells_per_height":12}`.
  These are illustrative values. Set actual laminate plies and [copper
  surface properties](PAIR.md) inside each section. Inspect extracted
  materials and geometry in the summary.
* **cutout** runs the [3D Maxwell solver](CUTOUT.md) for eight pairs in a
  bounded window. See the [short example](../examples/bank3d.json) and
  [16-via example](../examples/bank_vias.json). Use positive frequencies with up to 101 direct samples or an
  [adaptive sweep](ADAPTIVE.md). Several cutouts may share one grid. Only
  the first exports a field file. Use independent mesh and window sweeps
  instead of the quasi-TEM `mesh_check`. Inspect feed placement in
  `summary.json`. The first frequency and first differential excitation
  provide `field.vtu` and lane 1 is used for loss fractions.
* **hybrid** partitions a common routed bank into uniform sections and local
  full-wave windows. See the [planner checks](HYBRID.md) and [hybrid example](../examples/hybrid.json)
  and [setup guide](PORTS.md).
* **touchstone** inserts a single-ended PCB, via bank, connector or other
  characterized section. Use this for complex nonuniform geometry. Include
  the launch exactly once. No field continuity or radiation coupling is
  calculated across the artificial boundaries between sections.
* **independent** takes `paths`, an array of eight objects like
  `{"file":"runs/lane1.s4p","order":[1,2,3,4]}` in lane order. Use this
  fallback for individually characterized paths of different lengths.
  It sets all inter-lane coupling in that section to zero. Avoid using it
  to validate crosstalk from those paths.

This complete JSON template assumes a PCB and connector with preverified
canonical file order and an independently solved end-to-end reference.
Use the actual port numbers from **each** file. The example names below
stand for files you supply. Omit the reference object to simulate alone.

```json
{
  "baud_GBd": 53.125,
  "z0_ohm": 50,
  "planes": {"near": "TX pad edge", "far": "module pad edge"},
  "sections": [
    {"type":"touchstone", "name":"PCB including breakout", "file":"runs/pcb.s32p",
     "order":[1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,27,28,29,30,31,32]},
    {"type":"touchstone", "name":"Mated connector", "file":"runs/connector.s32p",
     "order":[1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,27,28,29,30,31,32]}
  ],
  "reference":{"file":"runs/ansys-full.s32p",
    "order":[1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,27,28,29,30,31,32]}
}
```

## Before comparing

1. Export single-ended S with fixed real references. Supply 32 distinct
   one-based indices per file, all eight **near** P,N pairs followed by all
   eight **far** P,N pairs. Lane 1 uses channel ports 1, 2, 17, 18.
   Check source names in `ports.csv`. A larger network such as a 64-port
   connector keeps unused ports matched to their original references.
   Selected ports are renormalized to the requested real impedance before
   cascade. With 50 ohms single ended, use 100 ohms differential and
   25 ohms common. Re-export conflicting HFSS impedance comments with
   consistent fixed references.
2. Match reference planes, de-embedding, polarity, loads, copper conductivity,
   roughness, dielectric dispersion and temperature. The `planes` field records
   assumptions only. If both solutions reuse the same connector, the exercise
   checks the remaining model and assembly. It cannot validate connector physics.
3. Omit grid keys to use reference samples or the first imported network's
   samples. Otherwise provide `frequency_hz` or a linear sweep with
   `start_hz`, `stop_hz`, `points` (2 to 4096 samples). Use a common band
   with fine phase sampling. Linear interpolation of complex S can bias loss.
   Extrapolation is rejected. Include Nyquist directly when possible.
4. For geometric sections set `mesh_check` true and use at least eight
   cells per height. It repeats the cascade with half the transverse density
   and records worst changes across lanes and frequencies. Also vary
   `padding_heights`. The solver meshes a 2D transverse section and propagates
   quasi-TEM waves. It does not mesh the entire 3D connector or board.
5. Inspect passivity, reciprocity and phase before interpreting tiny dB
   differences. Deep nulls make dB and phase errors unstable. Use complex
   errors there. A persistent 180 degree discrepancy can indicate swapped
   polarity even when loss agrees. Group delay uses unwrapped phase slopes.
   Power sums assume seven equal-power uncorrelated aggressors.

## Read the outputs

| File | What to check |
|---|---|
| report.html | Nyquist table, warnings, sweep plots and reference overlays |
| summary.json | Mesh, materials, per-lane extrema, reference errors and frequencies |
| ports.csv | Section, source index, name, channel index, end, lane and polarity |
| sweep.csv | Positive IL and RL in dB, signed coupling, conversion, phase and group delay |
| crosstalk.csv | All 56 ordered aggressor/victim combinations with near and far responses and optional reference errors |
| comparison.csv | Model and reference curves, model minus reference differences, wrapped phase and absolute complex errors |
| channel.s32p | Complete single-ended cascade with both propagation directions |
| lane1.s4p through lane8.s4p | Matched submatrices for individual downstream studies |
| model.json and manifest.json | Study settings, package versions and input hashes |

IL is −20 log10 |Sdd21|. Near and far RL use the same sign with Sdd11 and
Sdd22. Coupling and conversion use +20 log10 magnitude. Magnitudes have
a numerical floor of 1e−15. NEXT and FEXT are observed at the victim's
near and far ends for near-end drive. Delay spread is the largest minus
smallest lane group delay at Nyquist. Receiver timing margin requires a separate timing analysis.
