# Mixed single-ended and differential buses

Run these synthetic examples from the repository root. Each writes a self-contained
HTML report, summary.json, ports.csv, sweep.csv and a single-ended Touchstone file.

```sh
python -m emlab bus examples/bus_byte.json -o runs/bus_byte
python -m emlab bus examples/bus_vias.json -o runs/bus_vias
python -m emlab bus examples/bus_wide.json -o runs/bus_wide
```

| Example | Model | Output |
| --- | --- | --- |
| Byte | Eight data lines, a strobe pair and a mask | bus.s22p |
| Vias | Four singles and one pair on a synthetic KiCad via coupon, [automatic CUDA](CUDA.md) | bus.s12p |
| Wide | 64 data lines, eight strobe pairs, eight masks, clock pair and 14 command/address lines | bus.s208p |

The wide case is a sizing exercise on parallel traces with a common length.
It does not represent a routed memory board. The bus command models point-to-point
interconnects. Branching fly-by connections, active drivers, on-die termination,
training and timing compliance need separate models.

## Define a bus

List signals in physical order. Use one name for a single conductor and two names
in positive, negative order for a differential signal. Use the same order throughout
the cascade. For example, `"signals": [["DQ0"], ["DQS_P","DQS_N"], ["DQ1"]`
produces eight ports. Ports 1 through 4 are near-end conductors in the listed order,
then ports 5 through 8 repeat that order at the far end. The port map records both
numbers per net. All physical ports use the same real reference, default 50 ohms.

Specify the frequency grid and optional `z0_ohm` at the top level. List
`sections` in propagation order. Each joins all conductor ports simultaneously.

* `bundle` solves a coupled uniform cross section on the CPU. All traces have the
  specified width, thickness and length. `gap_mm` sets the edge gap within each
  pair and `pair_gap_mm` separates successive signals, including singles.
* `cutout` drives each named net against the reference net. All signal traces
  must cross both port faces. Specify layers, bounds, mesh and optional
  `backend` in the section. A cutout supports 2 to 32 conductors subject to
  mesh limits. Use the existing cutout controls to check convergence.
* `touchstone` takes a file and an explicit one-based `order` covering each near
  and far conductor. Unused source ports are matched. Check reference planes and
  polarity before cascading. The importer rejects extrapolation.

Use 2 to 256 conductors within the limits of each section. The dense sweep limit
is five million entries across all frequencies, counting the square of the
physical port count. The wide example fits up to 115 frequency samples under
this limit. Mesh and available memory can impose smaller limits.

## Read the results

The report shows both drive directions. Transmission and reflection are signed
20 log10 magnitudes. The receiver for each pair uses the normalized difference
of its conductor waves. SCD uses the normalized sum at the opposite end for a
differential drive. Unused common modes are matched. The full Touchstone file
retains all conductor coupling. PSNEXT and PSFEXT sum powers from all other
logical signals into the selected victim for equal uncorrelated incident powers.
The display floor is -300 dB. Group delay uses unwrapped transmission phase and
is unreliable around nulls or when the frequency grid undersamples phase.
