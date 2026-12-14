# Memory rank and lane timing

Generate the demonstration channels first. The supplied fixture reuses the synthetic pair from the study library.

```powershell
python -m emlab pair examples/pair_wideband.json -o runs/strobe
python -m emlab memory examples/memory.json -o runs/memory
```

The [two-rank example](../examples/memory.json) models 6400 MT/s data, a 3200 MHz clock and one command interval per clock cycle. The receiver limits and controller taps are illustrative. The unmodified example intentionally fails the second rank's write leveling. Its data window passes, but its strobe needs about 79.77 ps of launch correction. The final tap supplies only 60 ps, leaving the strobe 19.77 ps early against a 5 ps tolerance. Changing the write axis maximum from 24 to 32 allows the required shift. Confirm the actual hardware's tap settings before applying this adjustment.

## Paths and endpoint states

Each named rank contains one clock, a map of command/address signals under `ca`, and a map of lanes. Each lane contains a strobe and one or more individually named data paths. DQ names must be unique within the rank. File paths use the [same channel conventions](TOUCHSTONE.md) as the timing solver. Describe every file from controller to memory. Use differential paths for CK and DQS in the example. The physical ordering stays fixed and the solver reverses the transfer direction for reads. Extra `delay_ps` values shift electrical paths relative to that file. A delay-only path can exercise timing logic without a file, but cannot respond to electrical termination changes.

The `terminations` object supplies three operating states. Each rank may replace that entire object for rank-specific settings. In the write state `dq` and `dqs` use controller source resistances and memory receiver terminations. In the read state these represent memory drivers and controller loads. The command state supplies independent `clock` and `ca` settings. Resistances refer to the selected signal mode, so a differential setting in ohms applies across the pair. The [linear timing model](TIMING.md) normalizes against the zero-length divider and leaves other ports matched. Each state holds constant resistances for the full pattern. These settings cannot represent the transient switching of ODT at a burst boundary.

## Clock, command and leveling

* One data UI in picoseconds equals 1,000,000 divided by `rate_mtps`. The CK period lasts two data UI. The solver extracts the loaded clock's rising crossing using an alternating pattern at the physical CK rate, independent of command mode.
* Choose `command_cycles` 1 or 2. The CA symbol lasts that many CK periods. A command symbol launches `command.lead_ui` **data UI** before the selected rising CK edge, defaulting to the middle of the symbol. The solver passes the measured CK arrival to the timing engine as a delay reference. Each CA path uses its own propagation delay minus the specified launch lead. Controller and receiver timing settings use picoseconds.
* Write leveling compares the unwrapped DQS crossing at memory against the CK crossing plus optional `write.level.target_offset_ps`. On the supplied integer tap axis it minimizes absolute error with smallest movement breaking ties. It shifts DQS and the whole data group together, with data transitions launched half a data UI earlier than the strobe. It then recomputes the final strobe crossing and compares the residual with `tolerance_ps`. A write group needs both valid data and an in-tolerance strobe.
* Reads model edge-aligned launch and sampling half a data UI after the received DQS edge. Independent controller strobe and bit delay ranges under `read.auto_train` maximize the lane's worst margin. See [bounded tap training](TIMING.md). The result assumes per-rank, per-lane settings are available. The algorithm estimates a valid sampling point from the entire periodic pattern. It does not simulate a device's training protocol.

## Outputs and limits

`memory.csv` contains one row per signal plus a write leveling row per lane. For a level row the two margin columns both report tolerance minus absolute residual. All arrival and sample values reference their group's nominal launch, including any relative launch adjustment. The report plots the remaining margin versus a further sampling shift for each group. Inspect the separate leveling object in the summary even when the DQ curve is open. The top-level `worst_margin_ps` includes both leveling and sampling limits.

These are independent linear endpoint simulations over periodic NRZ patterns. Supply the appropriate loaded topology for each rank. There is no inferred shared-bus interaction, bank scheduling, burst sequencing, turnaround timing, discrete command decoding, nonlinear pin behavior or JEDEC compliance claim. The example's multiple DQ wires reuse one coupled-pair response for illustration, without simultaneous switching or supply modulation. Verify the fitted signal paths and setup, hold, uncertainty and leveling budgets against the actual devices. [Tests](../tests/test_memory.py) include deliberate tap saturation, a 1T versus 2T check, and direction-dependent transmission and loading.
