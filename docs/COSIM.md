# Remote-sense buck co-simulation

Run the [synthetic regulator and KiCad supply path](../examples/cosim.json) from the repository root.

```sh
python -m emlab cosim examples/cosim.json -o runs/cosim
```

The controller samples the voltage at the load once per switching cycle. A stepped load changes the current through the PCB. The voltage drop changes the ADC code and subsequent duty cycles. Dissipation in the active switch heats a shared thermal node and affects subsequent switch resistance.

## Layout and circuit

The optional `layout` object specifies a [board DC study](DC.md) with one source and one sink pad pair. The solver re-extracts the copper loop resistance at run start using a 1 A test load. The summary retains the board hash and mesh information. Review warnings and repeat at finer mesh pitch. Alternatively supply a nonnegative `loop_ohm` without a layout. The default is zero.

The output capacitor sits before the board path. Each `load_steps` pair specifies the zero-based cycle when a new load resistance in ohms takes effect. Include cycle zero. The load voltage equals the capacitor voltage times the load resistance divided by the combined load and loop resistance. The initial inductor current and capacitor voltage default to zero. The synchronous converter permits reverse current.

## Controller and solver

At each period boundary the solver applies any new load, rounds the remote voltage to the nearest `adc_step_V` and computes the error in volts. Duty before limiting equals target divided by input voltage plus proportional gain times error plus the integrator. The integrator starts at zero and updates for the next period by integral gain times error times period. Updates that push a saturated command farther into saturation are suppressed. Duty clips to the unit interval and rounds to a whole number of high ticks at the start of the cycle. The ADC has no range limit. Both quantizers round ties to even.

The electrical solver uses implicit midpoint integration for the switched series RL and shunt capacitor network. The conducting switch resistance equals `on_ohm` at ambient and scales linearly with temperature rise. Each integration step freezes this resistance and applies midpoint conduction power to an exact single-pole thermal RC update. Both switches share the same resistance model and junction temperature.

Use at least two `ticks` per period. Set optional `substeps` to refine integration without changing PWM resolution. The default is one. Limits are 50000 total ticks and 200000 integration steps. Compare multiple resolutions, especially near switching decisions. An ADC threshold crossing can change the control sequence.

## Results and limits

Inspect `report.html` and `transient.csv`. Each tick records the state at its start. The final row records the end state with the last held digital commands. Sampled peaks exclude intermediate substeps. The summary subtracts switch heat, layout losses, load energy and the change in LC energy from net input energy. A small residual checks arithmetic conservation only.

The solver implements a fixed Python controller and plant. It has no SPICE or VHDL-AMS parser, general frequency-dependent N-port, board thermal feedback, switch timing losses, dead time, protection logic or device parasitics. The thermal node and control settings are illustrative. [Tests](../tests/test_cosim.py) include constant-power thermal response, PWM quantization, power balance and refinement.
