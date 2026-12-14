# Circuit analysis

Run `python -m emlab circuit examples/circuit.json -o runs/circuit`. The [example](../examples/circuit.json) drives a 1.1 V rail through a 1 nH, 20 mOhm supply path. A 1 uF bypass with 8 mOhm ESR supports a 0.2 to 2 A current pulse. The initial output is 1.096 V. At 0.5 ns nominal time spacing the calculated minimum is about 1.038 V. The pulse, values and device assumptions are synthetic.

## Device input

Supply either an inline `devices` array of strings or a `file` pointing to a project-relative or local SPICE .cir file. Files have a mandatory title on the first line and .end on the final line. Blank lines and full-line asterisk comments are accepted between them. Put one device per line. Use ground node 0. Names are case insensitive and may include letters, digits and underscores. The first letter of the device identifier sets the type.

| Example line | Meaning |
|---|---|
| R1 in out 20m | Positive resistance in ohms |
| L1 in out 1n | Ideal inductance in henries |
| C1 out 0 1u | Ideal capacitance in farads |
| V1 in 0 DC 1.1 AC 1 90 | Differential voltage source with DC bias and a 1 V phasor at 90 degrees |
| I1 out 0 PWL(0 0 5n 2 10n 2) | Current flowing from out to 0, rising to 2 A after 5 ns |
| D1 out 0 dideal | Built-in Shockley diode, anode first |

All values use SI units. Scale factors are T, G, MEG, k, m, u, n, p and f. M means milli. Omit unit labels. Scientific notation is accepted. Sources may use a numeric bias alone or combine DC, AC and PWL terms in that order. The AC phase defaults to zero. PWL times in seconds must increase strictly from zero. The first amplitude supplies the DC bias and must agree with any explicit bias. The final amplitude is held thereafter.

The built-in diode has a saturation current of 1e-14 A, emission factor 1 and no series resistance, breakdown or stored charge. Only the literal model card emitted by this program is accepted. General models, subcircuits, controlled sources and analysis directives are unsupported. In particular, the regulated network from the separate rails study needs an external SPICE engine. Exported `circuit.cir` provides the devices, with analysis settings kept in the JSON study. No external simulator is launched.

## Studies and outputs

Provide `probe` as two node names in positive, negative order. The following example imports a deck and enables both optional analyses.

```json
{
  "file":"runs/circuit/circuit.cir",
  "probe":["load","0"],
  "ac":{"start_hz":1000,"stop_hz":1000000000,"points":601},
  "transient":{"stop_s":0.000001,"points":2001}
}
```

* **DC** uses modified nodal analysis with capacitors open and inductors shorted. A damped Newton iteration handles diodes at 300.15 K. The summary gives node voltages with respect to 0 and voltage source and inductor currents entering the first terminal. Every network must have a valid DC operating point.
* **AC** uses the linearized conductance matrix at that operating point. The probe sees the coherent sum of all applied source phasors. The sweep is logarithmic and positive. `sweep.csv` includes complex values, magnitude, phase and output-referred voltage noise density. The amplitude is a voltage. A unit source can be used to measure transfer gain or impedance.
* **Noise** uses uncorrelated one-sided current spectra of 4 kT/R for each resistor and 2 q (If + Is) for each diode. If is the forward component Is exp(Vd/Vt). The reverse component Is contributes independently. An adjoint AC solution transfers each source to the probe. Trapezoidal integration of the summed power spectrum over only the sampled band gives `noise_rms_V`. Refine the sweep near sharp resonances. Flicker noise and source noise are omitted.
* **Transient** starts from the solved DC state. First-order backward Euler inserts PWL knots into the requested uniform grid. The report and `transient.csv` include probe voltage. The table also gives voltage-source and inductor currents. Halve the step and compare extrema and settling before interpreting fast events. Numerical damping can suppress ringing.

The implementation caps device lines at 256 and nodal plus auxiliary unknowns at 128. Dense sweep work is bounded. Reduce the number of samples or simplify the circuit if the work limit is exceeded.

[Regression tests](../tests/test_circuit.py) cover RC transfer and integrated kT/C noise, diode bias and small-signal shot noise, time-step refinement, invalid circuits and a deck round trip. Correlation to measured devices and an independent SPICE implementation is outstanding.
