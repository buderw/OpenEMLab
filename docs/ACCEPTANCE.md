# PCB signal integrity acceptance profile SI-1

These are proposed OpenEMLab release requirements for passive PCB interconnects.
They are internal engineering targets. This profile makes no IEEE, JEDEC or
vendor certification claim. Freeze the limits, port map, frequency band, mesh
sequence and calibration inputs before opening each new DUT result. The first
evaluation of existing benchmarks is retrospective. Version any limit change.

## Release decision

A release claim applies only to a declared geometry class, bandwidth, reference
impedance, process range and solver configuration. Every applicable gate must
pass on every required case. Missing evidence blocks release. Never average
across boards to hide a failure. A diagnostic that meets a numerical limit
cannot qualify an undocumented fixture, fitted DUT or missing physics.

| Gate | Required limits |
| --- | --- |
| Numerical integrity | Finite, ordered, complete grid. Maximum singular value ≤ 1.000001, maximum absolute reciprocity error ≤ 0.000001 for equal real references. Every driven 3D solve has relative residual ≤ 1e-8. |
| Mesh and domain | Two successive refinements and an independent window expansion. Each change ≤ 0.10 dB transmission, 2° transmission phase, 0.02 complex reflection and 0.02 complex transmission, all peak absolute. Include a port sensitivity check. |
| Hybrid partition | On the same physical span, change the partition and compare with an independent full-volume solve. Same numerical limits as mesh and domain. |
| Measured transmission | Absolute magnitude error ≤ 0.50 dB at the 95th percentile and ≤ 1.00 dB peak. Wrapped phase error ≤ 5° at the 95th percentile and ≤ 10° peak. Absolute phase-slope delay bias ≤ 2 ps. |
| Measured reflection | Each end separately. RMS complex error ≤ 0.05 and peak ≤ 0.10, including nulls. |
| Resonance and material controls | Each measured resonance within 2%, effective Dk within 2%, four-inch modal loss within 0.5 dB at each published frequency. These are supporting checks only. |
| Coupling and mode conversion | For every relevant aggressor, NEXT, FEXT and conversion within 3 dB at the 95th percentile and 6 dB peak above the validated noise floor. No omitted matrix blocks. |
| Time domain | Identical bandwidth, DC treatment, window, rise time and reference planes. TDR impedance within 5% of nominal at the 95th percentile and 10% peak, feature timing within 2 ps. Pre-response energy below 0.1% with documented window leakage. |
| Whole bus | Every requested endpoint and branch mapped exactly once. Verify physical continuity, pin polarity, terminations, return networks, via geometry and coupling against reviewed CAD. Reopen export independently and compare all complex entries within 1e-9. CPU/GPU difference ≤ 1e-8 on representative small and large windows. |

Use native, aligned frequency grids. Relative dB and phase tests require a
measured through magnitude of at least -30 dB and 10 dB clearance from the
instrument floor. Report exclusions and score deep nulls separately by complex
error and resonance location. Use absolute wrapped phase differences without
fitted time shifts. Compute delay bias by linear regression of unwrapped
transmission phase error versus angular frequency on a contiguous band.
Missing coverage, unresolved phase wraps or skipped required subbands block
qualification. Check peak errors between sweep samples by direct solves at
critical frequencies. Do not infer continuous passivity from sampled checks.

## Evidence requirements

For each claimed class require at least three independently fabricated boards
from at least two builds, including an untouched holdout and worst-case
geometry. Include representative coupled vias, launches, discontinuities,
roughness and dielectric variants for a DDR claim. Repeated traces, different
ports and related structures from the same board do not add independent builds.
Require calibrated raw data, fixture removal or an explicit fixture model,
traceable port references, as-built stack and dimensions, temperature, at
least three reconnections and a measurement uncertainty budget. Require
the observed error plus expanded uncertainty to stay within the limit.
Flag out-of-range measured passivity for investigation. Never clip, silently
align, or use the evaluation DUT to fit inputs. Record input hashes, revisions,
software versions, hardware, runtime, memory and fallback diagnostics.

The automated scorecard covers a subset of these checks. Unknown metadata,
time-domain qualification, production coupling and blind validation require
additional evidence. Keep sign-off blocked while any of these are outstanding.

## Running the diagnostic scorecard

Run from the repository root with the project requirements installed.

```sh
python -m benchmarks.lpddr5_bus runs/lp5src/lpddr5-testbed.kicad_pcb --out runs/lp5bus
python -m benchmarks.lpddr5_coupled runs/lp5src/lpddr5-testbed.kicad_pcb
python -m benchmarks.lpddr5_isolation runs/lp5src/lpddr5-testbed.kicad_pcb
python -m benchmarks.lpddr5_partition
python -m benchmarks.acceptance --fetch
python -m benchmarks.acceptance --enforce
```

The first command requires the [Antmicro LPDDR5 testbed](https://github.com/antmicro/lpddr5-testbed/tree/cea331b8c5e3f1c47fce71aa02077f7295c96107).
It checks every exported complex value, frequency, reference impedance and pin
label against the in-memory screen using scikit-rf. Each signal is isolated.
The resulting off-block zeros have no physical crosstalk interpretation.

The parallel-run model adds selected same-layer coupling. Its isolation
control must reproduce the isolated network within 1e-6 peak complex change
when mutual terms are disabled. This check covers graph subdivision and
modal assembly. The separate 1e-9 export tolerance still applies.
See the [LPDDR5 benchmark guide](LPDDR5.md) for setup and limitations of the
matched-width partition study.

The acceptance command can run independently. Only `--fetch` downloads missing
[stepped-line data](https://scikit-rf.readthedocs.io/en/latest/examples/networktheory/Time%20domain%20reflectometry%2C%20measurement%20vs%20simulation.html).
It verifies five SHA-256 pins. Place the
[Gerber and VNA examples](https://github.com/antmicro/gerber2ems/tree/61136c9299acc6f844f48b40b02c4dbb6ff01b14/examples)
under `runs/gerber2ems/examples`. Other inputs are existing benchmark outputs
under `runs/{lp5,lp5bus,mtrl,meander_compare,field_holdout,ring,itera,stripline_materials}`.
Generate the LPDDR5 windows with the interface cases enabled. The scorecard
does not rerun these saved studies or establish their solver revision.
Use `--runs DIRECTORY` to change the input and output root.

Open `runs/acceptance/report.html` or inspect `checks.csv` and `summary.json`
in the same directory. Missing inputs are listed. The script can only block
release at present. Enforcement exits with code 2 even if all available
numerical comparisons pass, since the manual evidence gates remain open.

## Reading the first evaluation

* The 2018 stepped-line check uses 100 and 200 mm lines and two 50 mm shorts.
  Reference planes remove 50 mm at each end. The two remaining 20 mm sections
  use ideal impedance steps and the 3 mm line reference impedance. The fit
  uses straight-line propagation from 0.5 through 3 GHz only. Weak separation
  means |sin(beta times 0.1 m)| below 0.1. These points remain in the scores.
  No switch terms are supplied. The raw DUT passed sampled passivity but
  161 of 991 calibrated points exceeded the singular value limit, including
  points with adequate line separation. Resolve this before using the DUT
  for calibration of discontinuity models.
* Both Antmicro stubs use pinned artwork lengths, an ideal tee, a matched
  far end and alternate open or grounded tips. Pad, launch and assembly
  details remain unresolved. Even the open cases exceed the reflection
  target. The two stubs share a board.
* The earlier symmetric mTRL coupon uses the same predicted reflection at
  both ends. Adding discontinuity terms to the dispersive line reduced delay
  bias from 2.90 to 0.44 ps while increasing near-end RMS reflection error
  from 0.052 to 0.064. The reflection gate remains open.
* LPDDR5 comparisons use near +/− followed by far +/− and score the
  differential block. Both refinements of the first transition and its
  window expansion passed. The joined versus split 3D volumes differed by
  4.38 degrees in transmission. Both hybrid variants agreed with their
  refined straight-section controls, but the 75 micrometre port strip
  variant disagreed with the coarser 3D middle section. Prioritize a
  refined joined volume and independent interface checks before changing
  the material model. These are numerical controls without measured DDR data.

## Comparing VNA measurements with an extracted board

Use the one-port example after generating the Antmicro meander study.

```sh
python -m benchmarks.vna_ports examples/vna_meander.json --out runs/vna_ports/tight
```

For a 50 ohm Touchstone measurement of four pins, list the simulated pins in
the actual VNA cable order. The example below assumes all other terminals
are physically matched. Replace the path and loads with the actual test setup.

```json
{
  "simulation": "runs/lp5multi/return26_intact/clusters/strobes/multi.s186p",
  "measurement": "measurements/rdqs0.s4p",
  "ports": ["B.RDQS0_P_U1.Y13", "B.RDQS0_N_U1.W12", "B.RDQS0_P_J1.232", "B.RDQS0_N_J1.230"],
  "default_load": 50,
  "terms": {
    "SDD11": {"kind": "reflection", "drive": [1,2], "receive": [1,2]},
    "SDD21": {"kind": "through", "drive": [1,2], "receive": [3,4]},
    "SDD22": {"kind": "reflection", "drive": [3,4], "receive": [3,4]}
  }
}
```

Use one-based VNA port numbers for each term. A two-number list means a
positive and negative terminal in that order. For NEXT and FEXT, measure
aggressor and victim pins together, specify `kind` as `coupling` and provide
a calibrated `floor_db`. Unobserved simulation ports require explicit loads
or a default. Override individual simulated port names or one-based indices
in `loads` with a resistance in ohms, `open` or `short`. The reduction solves
multiple reflections from those loads. Frequency-dependent packages, mounted
devices and coupled fixtures require separate network models.

The reader accepts 50 ohm Touchstone or the Antmicro one-port CSV schema.
The measurement must contain every simulated frequency. The comparison uses
only those points and records the full measurement count. No fitted time
shift, smoothing, de-embedding or interpolation is applied. Establish common
reference planes first. Record calibration standards, fixture removal, cable
order, board revision, population, reconnects and noise floor. Keep at least
one board and lane group out of model calibration. Compare complex reflection,
loss, phase, delay and crosstalk on that holdout. A sparse simulation grid
cannot establish broadband compliance or support a reliable TDR by itself.

The Antmicro meanders and stubs test reflection on a different board.
The TE backplane comparison tests differential propagation on a held-out
length with measured launch information. Neither can qualify the LPDDR5
layout. That requires a board with known routing and matching measured
terminals, including data-to-data paths near the via groups.
