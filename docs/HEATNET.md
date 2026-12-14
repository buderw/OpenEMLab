# Compact thermal networks

Run from the project root.

```powershell
python -m emlab heatnet examples/heatnet.json -o runs/heatnet
```

The [package example](../examples/heatnet.json) has an isothermal die, lid and board. A cold plate extracts heat from the lid. The board loses heat through convection and radiation to the same fixed ambient. The input exercises idle, high power, reduced flow and recovery. It predicts a die peak of 81.83 °C and a board peak of 67.11 °C. Removing the die throttle violates a supplied limit. These values illustrate a synthetic system with user-supplied parameters. They have no hardware validation.

## Inputs and operating points

Use 1–64 uniquely named nodes and 1–128 named modes. Temperatures are in °C, time in s, power in W and absolute temperature differences in K. All conductances, heat capacities and coefficients are constant.

| Field | Meaning |
|---|---|
| ambient_C | Fixed air and radiative surroundings temperature. |
| nodes | Map of node names to thermal properties. Each node has one temperature. |
| links | Optional list of objects with node names `a`, `b` and positive `resistance_K_W`. Parallel paths add conductance. |
| modes | Ordered objects with distinct `name` and optional `power_W` map from node names to nonnegative watts. Omitted powers default to zero in each mode. |
| dt_s | Optional maximum transient step. Omit this and all durations for independent steady equilibria per mode. |
| cold_plates | Optional list of independent constant-UA liquid cold plates. |
| coolers | Optional list of constant-current thermoelectric devices. |

In a transient study each node requires `capacity_J_K` and can specify `initial_C` (default ambient). Every mode requires a positive `duration_s`. Each duration is divided into equal steps no longer than `dt_s`. Each mode uses the previous mode's final temperature field. The limit is 5,000 total steps. Compare results with a smaller time step before interpreting transient peaks.

Each node can have an `ambient_K_W` thermal resistance and a parallel exposed `area_m2` with `h_W_m2K` and/or `emissivity` from zero to one. The net radiated watts are εσA(T⁴ − Tamb⁴) with temperatures in kelvin and unit view factor to large surroundings. Set projected `solar_area_m2` and `absorptance` on the node to receive mode-specific `irradiance_W_m2` multiplied by both quantities. Avoid double counting cooling already included in measured resistances. Every connected component needs a path to ambient or to a cold plate.

### Voltage, frequency and throttling

A nonzero `switched_F` on any node requires global `voltage_V` and `frequency_Hz` in each mode. Its electrical demand is the specified node power plus switched capacitance × voltage² × frequency. Include switching activity in the effective capacitance. No leakage, regulator or voltage-drop model is inferred. Sweep independent modes in steady operation to evaluate thermal limits at different voltage and frequency corners.

Use a node's `throttle` object with `sensor` naming a temperature node, `setpoint_C`, positive `gain_per_K` and optional `minimum_fraction` in [0, 1]. Each step solves for the power fraction 1 − gain × (sensor − setpoint) clipped to the allowed range. The fraction applies to the entire requested electrical demand on that node. Solar and cooler powers are unaffected. This ideal proportional law has neither actuator lag nor sampling delay. A node's optional `limit_C` reports a separate margin and imposes no control action.

### Cooling models

For each cold plate provide a `node`, positive `ua_W_K`, `flow_kg_s`, `cp_J_kgK` and `inlet_C`. Each mode may override the inlet temperature and multiply mass flow by a positive `flow_scale` for all plates. The model uses C = mass flow × specific heat and extracts C(1 − exp(−UA/C))(Tnode − Tinlet) watts. The outlet temperature follows from this heat and C. UA remains constant when flow changes. Supply a calibrated UA within the intended operating range. This compact model omits pressure drop, pump curves and coolant storage.

A thermoelectric cooler connects nodes `cold` and `hot`. Use module-level `seebeck_V_K` (α), `current_A` (I), `resistance_ohm` (R) and `conductance_W_K` (G). Positive current pumps toward the hot node. Each side receives half the Joule heat. At absolute temperatures Tc and Th, cold-side extraction equals αITc − I²R/2 − G(Th − Tc). Hot-side injection equals αITh + I²R/2 − G(Th − Tc). Their difference is the electrical input. The model excludes supply losses and temperature-dependent properties.

## Results and checks

The solver uses backward Euler heat storage with a damped Newton solve for radiation and control. It checks nodal residuals and total energy balance. Electrical demand after throttling plus solar and thermoelectric input equals heat leaving through ambient, radiation and cold plates plus stored power. A negative cooling term indicates heat entering the node.

* `thermal.csv` records every solved endpoint, per-node power and temperature, each controller's sensor, error and power fraction, outlet temperatures and global balance. Steady rows use one-based mode numbers.
* `summary.json` includes per-mode final temperatures, peak temperatures, node limit margins and the highest residual. Overall limits include initial temperatures. Per-mode limits use solved endpoints only. Missing limits indicate unchecked nodes.
* `sensor_priority` ranks candidate locations by peak temperature. A rank assumes the whole node can be monitored. It ignores accessibility, sensor errors and local temperature gradients.
* `report.html` includes temperature and energy plots for multi-step sweeps. The steady mode axis represents distinct cases.

[Regression tests](../tests/test_heatnet.py) cover a series package resistance chain, RC decay and time-step convergence, radiation equilibrium with sunlight, cold-plate outlet balance, thermoelectric heat transport and a controlled voltage-frequency sweep. For spatial conduction and current redistribution in copper use the [solid thermal study](THERMAL.md). This network requires supplied equivalent parameters and does not infer them from layout.
