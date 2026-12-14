# Compact cooling circuits

Run `python -m emlab cooling examples/cooling.json -o runs/cooling` from the project root.

The [example](../examples/cooling.json) couples a recirculating liquid loop to a single-pass air circuit through a counterflow heat exchanger. A pump feeds two parallel blocks dissipating 110 W and 40 W. The fan pulls air through a grille and radiator. Curves, resistances, conductances and properties are synthetic. Replace them with calibrated values before assessing an assembly.

| Speed fraction | Liquid flow (L/min) | Air flow (L/min) | Peak wall (°C) |
|---|---:|---:|---:|
| 0.40 | 0.853 | 593.1 | 58.75 |
| 0.70 | 1.468 | 1052.1 | 55.18 |
| 1.00 | 2.119 | 1515.3 | 53.88 |

## Study inputs

Supply the primary circuit and an increasing `speeds` array of 1–61 fractions between 0.01 and 1. Each fraction scales both drivers relative to their individual rated curves. A fraction s gives a pressure curve s² times the original pressure at flow Q/s. The driver curve is interpolated linearly between specified points.

* For single-pass air or liquid cooling, omit `secondary` and `exchanger_ua_W_K`. The primary fluid enters at `inlet_C`.
* For a closed primary loop, specify both `secondary` and `exchanger_ua_W_K`. The secondary fluid enters at `inlet_C` and carries the entire heat load away. Only the primary can contain heat sources. Specify each exchanger side's hydraulic resistance through the corresponding circuit's series losses. The exchanger UA represents thermal coupling only.

Each circuit takes these properties.

| Field | Meaning |
|---|---|
| `rho_kg_m3`, `mu_Pa_s`, `cp_J_kgK` | Constant density, dynamic viscosity and specific heat. |
| `curve` | List of [flow in **L/min**, pressure in **Pa**] rows from zero flow to zero pressure. Flow increases and pressure decreases strictly. |
| `common` | Optional shared series path upstream of the split. |
| `branches` | Dictionary of 1–16 named parallel paths. Each has a list of 1–32 segments ordered upstream to downstream. A single branch represents an unbranched circuit. |

A segment requires a unique `name` within its path, a positive `diameter_mm` and some hydraulic resistance. Optional `area_mm2` defaults to a circular area. Specify the hydraulic diameter and actual flow area together for noncircular passages. Supply `length_mm` and `roughness_mm` for distributed losses, `k` for the sum of local losses referenced to bulk velocity, or a `screen` for a perforated obstruction. Omitted losses are zero. Avoid counting the same obstruction twice.

A screen needs `open_fraction`, `hole_mm` and a measured `re_k` list of increasing [hole Reynolds number, loss coefficient] pairs. Both Reynolds number and pressure coefficient use the velocity through the open area. K is interpolated on logarithmic axes. The product Re²K must increase strictly so pressure drop is invertible. The solver warns when an operating point uses a clamped endpoint.

Add `power_W` for a steady nonnegative heat input, `ua_W_K` for a wall-to-fluid thermal conductance, and optionally `limit_C` for a wall temperature bound. Heated or monitored segments require positive conductance. Provide at least one monitored or heated primary wall. A constant UA omits its dependence on flow or temperature. A speed sweep therefore reflects the changing fluid capacity rate at fixed exchanger and wall conductances.

## Method and checks

A bracketed scalar pressure solve enforces the common driver operating point. Each branch uses a second scalar solve to match its pressure drop to the parallel header pressure. In a segment, Darcy–Weisbach loss is (fL/D + K)ρv²/2 plus any screen loss. Darcy friction uses 64/Re through Re 2300 and the [Haaland approximation](https://pure.tue.nl/ws/portalfiles/portal/351500126/1257676-Development_of_a_Combined_Thermo-hydraulic_Model_to_Analyze_the_Design_and_Operation_of_a_District_Heating_Network_REVISION.pdf#page=18) from 4000 upward. The transition interval uses linear interpolation between the two endpoint values and emits a warning. The circular laminar result is approximate for noncircular ducts.

Each isothermal wall supplies Q watts to a fluid stream with capacity rate C = mass flow × specific heat. Its wall rise above entering bulk temperature is Q / [C(1 − exp(−UA/C))]. The fluid gains Q/C kelvin. At the branch exit the model mixes by mass flow. In closed-loop operation the [counterflow effectiveness–NTU relation](https://ht.readthedocs.io/en/latest/ht.hx.html) determines the hot-side return temperature from the total duty, inlet temperature and two capacity rates.

The [tests](../tests/test_cooling.py) compare pressure and flow with exact laminar pipe and symmetric parallel solutions. An independent logarithmic mean temperature difference calculation checks exchanger duty. Other cases check affinity scaling, wall temperature, perforation loss and malformed inputs.

## Outputs and limits

* `report.html` plots speed sensitivity when more than one speed is selected. `sweep.csv` includes each operating point. Hydraulic power is the sum of pressure rise × volume flow across drivers. Driver efficiency and motor heat are excluded.
* `paths.csv` contains segment flow, velocity, pressure drop, exit gauge pressure relative to the return header, Reynolds numbers, inlet and exit bulk temperatures, and any wall temperatures and margins. The separate exchanger applies heat exchange after the two modeled paths. The secondary's final temperature is `secondary_exit_C` in the sweep.
* `summary.json` gives primary flow at the highest requested speed, the worst primary wall temperature over all speeds, maximum energy mismatch, and number of wall-limit violations counted per segment and speed.

The calculation is one-dimensional, steady, single phase and incompressible. It excludes gravity, leakage, fan stall, developing flow, pressure recovery between dissimilar sections, fluid storage, natural convection and three-dimensional recirculation. Inspect operating ranges, property data and heat-transfer assumptions independently. This module has no hardware correlation.
