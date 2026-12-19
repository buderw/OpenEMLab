# Transformer cycle analysis

Run the [synthetic transformer](../examples/magnetics.json) from the project root.

```sh
python -m emlab magnetics examples/magnetics.json -o runs/magnetics
```

Specify primary and secondary turns, effective magnetic path length excluding the air gap, cross-sectional area, winding resistances and a resistive secondary load. Each `drive_us_V` row pairs a duration in microseconds with a constant **induced** primary voltage. The source must also supply the primary winding drop. The cycle must have zero net volt-seconds.

The solver integrates voltage divided by primary turns and core area to obtain flux density. Optional `center_T` sets the midpoint of the extrema, which can differ from the time average. Supply a strictly increasing first-quadrant `BH_T_A_per_m` table starting at the origin. The solver mirrors it through the origin and rejects excursions beyond its range.

Core field times path length plus gap field times gap length gives magnetomotive force. The primary carries the corresponding magnetizing current and the reflected load current. Integration splits the waveform at every crossed B-H knot. RMS values and winding losses include the resulting changes in slope. Use the reported RMS values for power calculations because the plotted samples are unevenly spaced.

The exported `model.cir` defines a four-terminal SPICE subcircuit named TX. Instantiate it with `X1 in return out common TX`. The first and third terminals are dotted. The model uses the tangent at the selected flux midpoint, taking the higher absolute flux segment at interior knots. Coupling is unity. Some simulators need additional leakage inductance to avoid singular ideal circuits.

This model omits hysteresis, eddy loss, leakage flux, fringing, capacitance and heating. The SPICE subcircuit does not reproduce large-signal saturation. [Regression checks](../tests/test_magnetics.py) cover triangular flux, turns ratio, energy balance, bias and invalid drives.
