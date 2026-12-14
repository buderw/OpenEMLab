# Electrical heating of 3D copper

[Coupled steady study](../examples/feedback.json) · [Fixed-loss transient](../examples/thermal.json) · [Tests](../tests/test_thermal.py) · [Copper mesh](SOLID.md)

Run from the project root.

```sh
python -m emlab solid examples/feedback.json -o runs/feedback
python -m emlab solid examples/thermal.json -o runs/thermal
```

Both studies transfer integrated copper watts per tetrahedron directly to the thermal mesh. Extra circuit contact dissipation is excluded. The steady nodal field is stored as `steady_C` in `solid.vtu` and displayed in the rotating surface viewer. Probe a surface triangle for its mean temperature. The summary reports the peak node and heat balance.

| 5 A via example | Copper power | Peak | Effective film | Terminal sinks |
|---|---:|---:|---:|---:|
| Fixed resistivity | 1.284 W | 86.6 °C | 0.878 W | 0.406 W |
| Spatial feedback | 1.581 W | 105.2 °C | 1.107 W | 0.474 W |

The coupled case drops 316.1 mV across the supply and return conductors after nine iterations. Both examples start with a specified resistivity of 1.724 × 10⁻⁸ Ω m. The fixed model uses that value throughout. The coupled model treats it as a 20 °C reference and adjusts it even on the first iteration at 25 °C ambient.

## Thermal settings

* conductivity_W_mK is the scalar thermal conductivity of the copper. ambient_C sets the starting and sink temperature.
* ambient_terminals fixes the named electrode nodes to ambient, which represents ideal heat sinking. effective_h_W_m2K applies an effective film over every outer copper face, including buried copper and drill walls. Each disconnected region needs a heat path. An unpowered island also needs a boundary condition.
* With fixed resistivity the optional transient object gives volumetric_heat_capacity_J_m3K, dt_s and steps. A lumped heat capacity and backward Euler update model a constant input starting at ambient. thermal.csv contains time, instantaneous peak and temperature at the eventual steady peak location.
* For steady coupling, add `feedback` inside `thermal` and omit `transient`. Specify `reference_C` and a positive `alpha_per_K` for the copper. The example uses an illustrative linear coefficient of 0.00393/K. Verify the coefficient and temperature range against the actual conductor.

## How steady feedback works

Each iteration starts from a nodal temperature field, initially ambient. Each tetrahedron gets a resistivity `rho_ohm_m × (1 + alpha_per_K × (mean_node_C - reference_C))`. The electrical solve updates the current distribution, terminal voltages and Joule losses. Heat conduction then updates all nodal temperatures using a reusable factorization. Thermal conductivity stays constant.

The maximum absolute nodal temperature change and the maximum absolute change in electrical potential across all circuit degrees of freedom must both settle. The respective defaults are `temperature_tolerance_K = 0.001` and `voltage_tolerance_V = 0.000001`. The solver rejects nonpositive resistivities and fails if both tests have not passed by `max_iterations` (default 40, range 2–100). Convergence alone cannot establish mesh accuracy or thermal stability under changing loads.

Inspect `thermal.feedback.trace` in the report or summary JSON for the iteration history. The first voltage change is null because no previous electrical solution exists. The exported voltage, current density and cell field `rho_ohm_m` belong to the last electrical solve. The displayed steady temperature includes the final heat update, so recomputing resistivity from that temperature may differ within the final tolerance. The summary's top-level `rho_ohm_m` is the input reference value and `rho_range_ohm_m` gives the actual minimum and maximum. The viewer reports cell resistivity in nΩ m.

## Verification and limits

The tests compare two straight conductors of length L and section A with insulated sides and ends held at the reference temperature. With constant current I, reference resistivity ρ, temperature coefficient α and thermal conductivity k, define `u = I L sqrt(ρ α / k) / (2 A)`. Below the first singularity at π/2 the analytical peak rise is `(1/cos(u) - 1)/α`, and loop resistance is `2 ρ L tan(u)/(A u)`. At 2 A the 1 mm pitch example matches both within 0.005%. The tests also check transient settling, contact loss exclusion, energy balance and rejection of failed iterations.

Cooling assumptions are illustrative and lack hardware correlation. The model omits substrate conduction, packages and enclosures, radiation, contact heating, solved air or coolant motion, and transient electrical feedback. Do not use the example temperatures as component limits.
