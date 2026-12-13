# One-way electrical heating

[Example](../examples/thermal.json) · [Tests](../tests/test_thermal.py) · [Copper mesh](SOLID.md)

Run `python -m emlab solid examples/thermal.json -o runs/thermal`. A study with a thermal object solves electrical conduction first and uses the integrated copper watts per tetrahedron as a fixed heat source. Extra circuit contact dissipation is excluded. The steady nodal field is stored as steady_C in solid.vtu and displayed in the rotating surface viewer. Probe a surface triangle for its mean temperature. The summary reports the peak node and heat balance.

* conductivity_W_mK is the scalar thermal conductivity of the copper. ambient_C sets the starting and sink temperature.
* ambient_terminals fixes the named electrode nodes to ambient, which represents ideal heat sinking. effective_h_W_m2K applies an effective film over every outer copper face, including buried copper and drill walls. Each disconnected region needs a heat path. An unpowered island also needs a boundary condition.
* The optional transient object gives volumetric_heat_capacity_J_m3K, dt_s and steps. A lumped heat capacity and backward Euler update model a constant input starting at ambient. thermal.csv contains time, instantaneous peak and temperature at the eventual steady peak location.

The example dissipates about 1.284 W and predicts a peak around 86.6 °C with its illustrative boundary conditions. About 0.878 W flows through the effective film and 0.406 W through fixed-temperature terminals. The test suite compares a uniformly heated rod against its closed-form peak rise, checks transient settling and verifies energy balance. This does not validate the assumed board cooling.

The model lacks substrate conduction, package and enclosure geometry, radiation, solved air or coolant motion, temperature-dependent electrical resistance and electrical feedback. Do not use the example temperatures as component limits. The next milestone is a coupled copper and dielectric heat model with measured interfaces and spatially varying resistivity.
