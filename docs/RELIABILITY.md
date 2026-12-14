# Compact reliability studies

```powershell
python -m emlab reliability examples/reliability.json -o runs/reliability
```

The [example](../examples/reliability.json) uses invented geometry, material data, loads and life calibration to exercise the calculations. Across 1,000 repeats of a 4.5-hour block it estimates joint damage of 0.191 and electromigration damage of 0.0169 on their respective input curves. The laminated strip reaches 6.30 MPa absolute axial stress and 0.00933 mm absolute bow. These values do not predict the service life of a particular product.

## Missions

Set `repeats` to the number of identical blocks. Use one of these inputs.

* `states` lists 1–5,000 ordered dwells with `duration_s`, a map of `temperature_C` by node and, when evaluating electromigration, a nonnegative conductor current density `density_A_mm2`. Optional `force_N` and `moment_N_mm` load the beam.
* `heatnet` embeds a complete [transient compact thermal study](HEATNET.md) as a JSON object. The solver transfers each step's endpoint temperatures and duration. Define `mode_loads` keyed by mode name for current density and mechanical resultants. Those loads remain constant over each mode. This is a one-way temperature transfer. Neither current density nor applied force is inferred from thermal power.

The block closes from the last state back to the first for cycle counting. A repeated transient assumes the same thermal profile each time. Include recovery or supply a periodic steady profile. The CSV holds one block by end time. Electrical and mechanical loads are held for each dwell even though charts connect endpoints with lines. Use finer intervals for continuous ramps.

Select any combination of the following three calculations. Specify `reference_C` as the stress-free temperature for the beam and joint. Fit every calibration to the relevant materials, geometry, test range, statistic and failure endpoint.

## Electromigration

Apply [Black's relation](https://www.iue.tuwien.ac.at/phd/wessner/node25.html) relative to a measured conductor lifetime. Assign `node`, `reference_A_mm2`, `reference_C`, `reference_hours`, positive current-density `exponent` n and `activation_eV` E inside `electromigration`.

The damage rate per hour equals (J/Jref)ⁿ exp[(E/kB)(1/Tref − 1/T)] / reference_hours. Temperatures in this expression are absolute kelvin and kB is 8.617333262145 × 10⁻⁵ eV/K. Zero current contributes zero. The calculation sums rate × dwell hours and reports the equivalent constant-duty lifetime as block hours divided by block damage, or null for zero damage. Its statistic follows the calibration. A median lifetime input does not yield a population mean. The linear accumulation assumption omits recovery, stress backflow and direction-dependent effects.

## Solder joint cycling

Specify `package` and `board` with a thermal `node` and `cte_ppm_K` each. Supply signed distances from the neutral point `x_mm`, `y_mm` and positive joint `height_mm`. The free differential strain is the package thermal expansion minus the board thermal expansion relative to the common reference temperature. Multiplying by each offset and dividing by joint height gives the estimated shear components.

Cycle counting uses the signed radial shear from the same expression with the radial distance. Sign is retained across heating and cooling. The algorithm discards duplicate and monotonic intermediate values, rotates the periodic reversals to the largest peak, closes the block and counts nested ranges. It applies a Miner sum over the full cycles. Each cycle contributes (range / reference_range)ᵐ / reference_cycles. Provide a dimensionless full shear `reference_range`, measured `reference_cycles` and fitted positive `exponent` m. The calibration must describe this exact nominal range definition. A local inelastic strain-amplitude curve cannot be substituted without conversion and validation.

This approximation omits package constraint, solder creep, multiaxial plasticity, ramp-rate and dwell corrections. The damage index is a screening quantity. A value of one represents the chosen curve's nominal criterion. The two mechanisms use different calibrations, so `max_damage` reports only the larger index. The model does not combine them into a failure probability.

## Laminated strip stress and bow

Define `length_mm`, `width_mm` and a bottom-to-top list of bonded `layers` inside `beam`. Each layer has a temperature `node`, `modulus_MPa`, `thickness_mm` and `cte_ppm_K`. The strip is free to extend and bend with an optional applied axial force and moment about its geometric midplane. The solution assumes linear elasticity, perfect bonding, plane sections and a uniform temperature across each layer.

With z positive toward the top, axial stress in layer i is Eᵢ(ε₀ + κz − αᵢΔTᵢ). Integrating stress and its first moment through the section gives two simultaneous equilibrium equations for midplane strain and curvature. Reported signed bow is κL²/8 under the small-rotation approximation. The CSV includes both faces of every layer. Repeated histories are quasi-static. Plate twist, supports, interfacial stress, mechanical inertia, viscoelasticity and process-induced residual stress require additional models.

The beam and joint are separate idealizations. The joint estimate uses unconstrained thermal strain independent of the bonded beam. [Analytic tests](../tests/test_reliability.py) check a symmetric bilayer with unequal temperatures, force and moment equilibrium, nested cycles, the reference lifetime and a transferred thermal history.
