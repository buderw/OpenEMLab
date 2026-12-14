# Extract a package thermal network

Run the synthetic study and replay its extracted network from the project root.

```powershell
python -m emlab package examples/package.json -o runs/package
python -m emlab heatnet runs/package/heatnet.json -o runs/replay
```

The [example](../examples/package.json) stacks two silicon layers with an adhesive, an underfilled 8 × 8 solder array and a PCB with the foil geometry from [the differential pair board](../examples/board_pair.kicad_pcb). Sixteen thermal wire links in parallel join the upper die to a board cell. The stack is synthetic. The copper pattern is a geometric example and the solver assumes thermal contact across each touching surface without checking electrical pad connectivity.

The 19-cell network predicts a peak of 108.01 °C in the active state at 25 °C ambient with the specified films. Its modeled mass is 0.832 g. A unit power change on the upper die increases its own area-weighted mean temperature by 75.52 K/W for this boundary condition. The simultaneous base-die load also contributes to the active peak. The small number of cells makes this a workflow demonstration. Refine the grid, measure interfaces and verify cooling before using these predictions in a design.

## Define a stack

* Specify increasing `x_mm` and `y_mm` arrays of grid **edges** in PCB coordinates. The grid bounds define a rectangular model area. Board outlines, cutouts and the physical dimensions of unmodeled fixtures are not inferred.
* Supply material records keyed by name. Each needs scalar `k_W_mK`, `density_kg_m3` and `cp_J_kgK`. The solver uses constant properties for each material.
* List layers from bottom to top. Give each a unique `name`, `material`, positive `thickness_mm` and optional `limit_C`. The optional `extent` lists the left, lower, right and upper edge **indices** [i0, j0, i1, j1]. The default covers the full grid. Each upper tile must rest on another tile, with at most 64 tiles in the assembled model. Each tile name appends its zero-based x and y indices to the layer name, for example `Die_2_1`.
* Specify the common ambient temperature `ambient_C`. Supply `bottom_h_W_m2K` and/or `top_h_W_m2K` on the exposed horizontal faces. A missing film is adiabatic. Top cooling applies to each exposed step, including the uncovered perimeter of the substrate. All vertical sides are insulated.
* Supply `modes` with unique names and optional `power_W` maps from layer name to total nonnegative heat. Each layer's power spreads in proportion to tile area. For transient operation add positive `dt_s` and `duration_s` for every mode. See the [network solver](HEATNET.md) for integration limits and storage conventions.

## Conductors and attachments

A layer can have either a `foils` object or a `bumps` object. Use separate material layers for the die attach and underfill. A foil layer's full thickness includes the conductor thicknesses. The remaining material fills the intervening thickness and gaps.

| Object | Parameters and assumptions |
|---|---|
| `foils` | Supply `board` as a KiCad file path and `metal` as a material key. The model unions named copper on each foil, intersects it with every tile and multiplies each clipped area by its stackup thickness. Use a planar, filled coupon without vias, holes or unassigned copper. Metal outside the chosen rectangle is excluded. |
| `bumps` | Supply `metal`, `origin_mm` for the first center, `pitch_mm` for x and y, `count` as [columns, rows] and `diameter_mm`. Cylinders span the full layer thickness. Use at most 4096 sites. Each cylinder must fit within one tile and avoid its neighbors. Equivalent diameters approximate the cylindrical heat path of formed solder joints. |
| `wires` | Optional top-level list of groups. Each group connects cells `a` and `b` through a specified wire `material`, `diameter_mm`, `length_mm` and optional `count`. The length must span the two cell centers. The network adds a parallel axial path kA/L and splits its mass and heat capacity equally between endpoints. No wire-loop coordinates or pad spreading are inferred. |

## Extraction method

For local metal fraction f, the two effective conductivity estimates are the parallel mixture (1−f)k₁ + fk₂ and the series mixture 1/[(1−f)/k₁ + f/k₂]. Planar copper uses the parallel value in x and y and the series value through thickness. The orientation reverses for bump columns. These bounds approximate directionality. They do not capture copper pattern connectivity, anisotropy between x and y, or local constriction near individual joints. Mass and heat capacity use volume-weighted density and volumetric heat capacity.

A shared face connects neighboring tile centers through two half-thickness resistances in series. Each term is L/(2kA) using its own directional conductivity and cell length normal to the interface. An exposed film has an additional resistance of 1/(hA) between the solid surface and ambient. Interfaces use perfect contact. Represent known thermal interface resistance explicitly as a thin material layer. The [verification tests](../tests/test_package.py) cover the one-dimensional slab solution, DC thermal reciprocity, transient storage, mass under grid refinement and direct network replay.

## Outputs

* `heatnet.json` is a standalone [thermal network](HEATNET.md) input with effective nodal capacities, powers, links, limits and cooling coefficients. Edit it to attach a compact cooler or change individual cell powers.
* `stackup.csv` records tile centers, dimensions, inclusion fractions, conductivities and masses. Wire mass is reported separately in the summary.
* `interconnects.csv` lists generated bump sites and thermal bond-wire groups.
* `summary.json` includes the peak over all simulated conditions, each mode's endpoint temperatures, and `transfer_K_W[source][monitor]`. The transfer matrix uses independent steady one-watt layer drives and area-weighted layer temperatures, including when the mode solve is transient. It depends on this model's geometry and films. These values have no JEDEC fixture qualification.
* `report.html` plots final area-weighted and hottest-cell temperatures by layer for each multilayer mode. Its final-cell values can differ from transient peaks.

Electrical currents, Joule loss generation, internal hot spots below the cell scale, radiation and air motion require separate models. Supply electrical losses as thermal powers and validate against measurements when available.
