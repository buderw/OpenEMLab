# Board and copper heat transfer

See [package temperatures and board cooling](ASSEMBLY_HEAT.md) for optional junctions, shared heatsinks, mapped convection and power-density inputs.

## Laminated boards

Run these synthetic IPC-2581C examples from the project root.

```sh
python -m emlab solid examples/laminate.json -o runs/laminate
python -m emlab solid examples/component_heat.json -o runs/component_heat
python -m benchmarks.laminate
```

The [coupled example](../examples/laminate.json) drives a 1 A supply and
return path while applying 60 mW to a rectangular component footprint.
Open report.html for voltage and current, then follow **Inspect the full
thermal stack** to laminate.html for the complete temperature field.
Select a region to inspect the resin or an internal dielectric. The
surface colors are triangle means. The reported maximum is nodal.
The copper and full thermal volumes are in solid.vtu and laminate.vtu.

The [thermal-only example](../examples/component_heat.json) uses
`thermal_only: true` with two heat sources and no electrical stimulus.
Open report.html to inspect steady temperature. The optional transient
starts at ambient and holds source powers constant. Inspect thermal.csv
for peak history and thermal.energy in summary.json for integrated
input, stored heat, film removal and terminal removal in joules.
The 60 second run deposits 4.8 J. About 0.947 J remains in the structure.
It uses different loads and clamps from the coupled example.

### Inputs and assumptions

* Put `laminate` and `sources` under `thermal`. All named copper is
  included, even on electrically inactive nets. Use a single closed
  straight-edged Edge.Cuts profile or rectangle, a complete stack with
  positive thicknesses, and the [solid solver geometry subset](SOLID.md).
  Removed lands and backdrilled barrels remain unsupported here.
* Provide `conductivity_W_mK` for copper. Inside laminate, provide
  `resin_W_mK` for the unoccupied portion of each foil thickness and one
  effective `gaps_W_mK` entry per adjacent pair of copper layers, in
  stack order. Thermal properties are independent inputs. The model
  assumes isotropic conduction and perfect interfaces. It shares nodes
  between metal and dielectric and excludes the dielectric from DC.
* Set `top_h_W_m2K` and `bottom_h_W_m2K` inside laminate. Both default
  to zero. They apply to the entire intact horizontal board surface,
  including source footprints. Edges and hole walls are insulated.
  Use at least one positive film or fixed ambient terminal. Electrical
  contact resistor heat, package bodies, radiation and air motion are
  excluded. Do not also supply the copper-only effective film option.
* Each source needs a unique name and positive `power_W`. Use either
  a unique outer surface `pin` or `side` (top or bottom) with
  `bounds_mm` in xmin, ymin, xmax, ymax order in the converted board
  frame. The entire footprint must fit without crossing a drill. The
  power is distributed by face area. Overlapping inputs add. Do not
  include heat already counted as copper loss. Footprint temperatures
  do not predict die junction temperature.
* In a fixed-power transient set `volumetric_heat_capacity_J_m3K` in
  transient for copper and in laminate for resin and dielectric. Thermal
  feedback is steady only. `gap_cells` controls vertical dielectric
  subdivisions and must agree with barrel_cells where barrels cross.

### Numerical checks

The [slab regression](../tests/test_laminate.py) applies uniform heat
flux to two copper plates and one dielectric with a bottom film.
The temperature rise equals the flux multiplied by the sum of each
thickness divided by its conductivity plus the reciprocal film coefficient.
The tests also cover source coverage, energy conservation, plated vias
and open drills. These checks do not establish hardware accuracy.

The refinement benchmark writes runs/laminate_refine/report.html and
refinement.csv. It changes only the in-plane target pitch.

| Pitch (mm) | Tetrahedra | Loop drop (mV) | Peak (°C) | Footprint mean (°C) |
|---:|---:|---:|---:|---:|
| 0.75 | 28,248 | 51.285 | 70.67 | 51.10 |
| 0.50 | 42,240 | 51.225 | 70.37 | 51.38 |
| 0.35 | 82,464 | 51.321 | 71.26 | 51.82 |
| 0.25 | 142,944 | 51.329 | 71.31 | 52.01 |
| 0.20 | 211,968 | 51.348 | 71.42 | 52.09 |

## Copper-only studies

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

Cooling assumptions are illustrative and lack hardware correlation. The copper-only model omits substrate conduction, packages and enclosures, radiation, contact heating, solved air or coolant motion, and transient electrical feedback. Do not use the example temperatures as component limits.
