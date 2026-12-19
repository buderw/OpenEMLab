# Charge buildup and threshold discharge

Run the [synthetic two-reservoir example](../examples/charging.json) from the project root.

```sh
python -m emlab charging examples/charging.json -o runs/charging
```

Use this workflow for sensitivity studies with supplied capacitances, resistances and trigger levels. All values in the example are artificial. It cannot establish insulation safety, withstand voltage, clearance, lifetime or compliance.

## Model

Each surface or internal node represents a charge reservoir. Region names label locations. Coupling and transport depend on the supplied path parameters. Every path joins two distinct nodes, with "0" denoting the reference. Each contributes parallel capacitance and leakage conductance. Ensure all reservoirs connect capacitively to reference, directly or through other nodes.

Give each injection row a zero-based starting step and a map of signed currents in amperes. Positive current enters a node. The first row starts at zero. Every change replaces the entire map, so omitted currents become zero. The analysis runs for steps times step_s. Initial node potentials default to zero.

For temperature_C, supply a number or an object such as `{"file":"runs/thermal/summary.json"}` to use thermal.steady_peak_C from a prior study. This single temperature applies to the full network. Each path has an assumed trigger magnitude equal to gap_mm times strength_V_mm times the factor 1 + strength_per_K times (temperature_C minus 25). The strength is the specified value at 25 degrees Celsius.

* When absolute path voltage reaches the threshold, an additional resistor arc_ohm switches on in parallel with leakage.
* An air path switches off again at or below hold_fraction times its threshold.
* A solid path stays conductive until the end of the run. This represents an irreversible short within the simulation.

## Check the result

The solver uses backward Euler for each fixed switch state. Switches update at sample boundaries, so a threshold reached at the final timestamp is reported even though no later discharge can be integrated. Inspect transient.csv for voltage, free nodal charge and switch state. Negative path margin means that the sampled peak exceeded its assumed threshold.

The per-node charge residual includes both ordinary leakage and switched conduction. The energy residual subtracts the change in electrostatic energy, both resistive losses and the numerical damping from work supplied by the injection sources. A small residual checks bookkeeping only. Halve step_s and double steps and injection step indices to check event counts, onset times, peak fields and energy convergence.

This lumped approximation omits spatial particle transport, field enhancement, ionization kinetics, arc propagation, heating feedback and material aging. The [tests](../tests/test_charging.py) cover exponential RC response, thermal input, negative initial voltage, repeated air events, solid latching and conservation.
