# RC model reduction and state exchange

Run the [six-node ladder](../examples/rom.json) from the project root.

```sh
python -m emlab rom examples/rom.json -o runs/rom
```

## Extract a model

Use passive R and C device lines or a circuit file as in the circuit solver. A generated die.cir from diegrid also works with its ideal supply pins grounded for small deviations. Use up to 256 devices. Specify up to eight independent pairs of lowercase node names as ports. Positive current enters the first node and leaves the second. The sampled output is first voltage minus second voltage.

For the standard diegrid example use n2 and n42 for cell (2,0), power then return, with negative currents for loads. The result represents deviations from the unloaded rail voltage. Supply connectivity must provide a DC reference. Nonlinear devices, inductors, singular conductance matrices and general SPICE subcircuits are unsupported.

The descriptor is C dx/dt + G x = B i, with output B transpose times x. Starting with inverse G times B, the solver forms an orthonormal block Krylov basis by multiplying repeatedly by inverse G times C. Parameter moments counts blocks including the starting block. A congruence projection preserves the positive definite conductance and positive semidefinite capacitance. The ideal open-circuit DC impedance matrix appears in dc_ohm. The full and reduced transient use the same backward Euler steps. Increase moments to check accuracy and decrease time steps independently to check integration error.

## Replay and exchange

Supply increasing time_s from zero, a current_A row per sample in port order, and optional nonnegative shunt_S values across ports. The first sample initializes DC equilibrium. The shunts are external and may change between studies.

To replay, replace devices, ports and moments with a single file pointing to rom.json or rom.mat. Set resume to true to start at the saved final state instead of DC. Keep the original port order. Use a new output directory.

The MATLAB file includes real G, C, B and the column x_final. Its states, current_A and voltage_V have one row per time sample. For offline coupling, load the file in MATLAB, advance the system in the same basis, then save G, C, B and x_final with the -v7 option to resume in OpenEMLab. This workflow excludes live synchronization, FMI and arbitrary state-space conventions.

[Regression tests](../tests/test_rom.py) check ladder DC resistance, first-order decay, diegrid translation, full-order equivalence and both state exchanges.
