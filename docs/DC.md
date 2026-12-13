# DC power delivery

Run these examples from the OpenEMLab directory in PowerShell.

```powershell
.venv\Scripts\python.exe -m emlab dc benchmarks/dc_loop.json --fields -o runs/strip
.venv\Scripts\python.exe -m emlab dc examples/dc_vias.json --fields -o runs/vias
.venv\Scripts\python.exe -m emlab board examples/board_vias.json --fields -o runs/board-vias
.venv\Scripts\python.exe -m pytest tests/test_dc.py -q
```

The commands save results locally and never launch a browser. To inspect a run, open its **report.html**. Choose a sheet and field, zoom with the wheel, drag to pan and click a point to pin or release a probe. The default view preserves plan dimensions. **Stretch axes** enlarges thin strips independently along X and Y, which distorts shapes. Select **Mesh** to inspect triangle edges. Gray areas are floating copper. The color range updates for each sheet and field.

## How to read the results

The source voltage is measured at its external terminals. A fixed-current load draws from its positive terminal and returns exactly that current through its negative terminal. The load voltage subtracts the local return potential. At 5 A, the two 100 mm strips in the benchmark each lose 123.143 mV. The load receives 0.753714 V from a 1 V supply, with a total loss of 1.23143 W. A measurement from the positive load pad to the source ground alone would overstate the voltage at the load.

**summary.json** includes the source and return currents, terminal voltages, each load's voltage and drop, signed via currents, contact and via dissipation, sheet loss, maximum element current density and conservation checks. The single-load case also reports loop resistance at the top level. Current signs follow each via's `from` to `to` direction. Contact current is positive into the sheet from the external terminal. Contact resistances offset external terminal voltages from sheet potentials. Unpowered islands have null field values.

**fields.json** contains zero-based triangle connectivity, node positions in metres, node potentials in volts, element thickness in metres, element current density vectors in A/m² and element losses in watts. The viewer converts coordinates to mm, current density to A/mm² and sheet heating to mW/mm². It displays piecewise linear potentials and constant current density per triangle. Heating excludes via and contact losses, which appear separately in the side panel. Positive Y points down for KiCad board data and up for rectangular sheet studies.

## Model inputs

For rectangular coupons, copy [dc_vias.json](../examples/dc_vias.json). Each sheet is an independent conductor with dimensions `size_m` in X and Y, optional `origin_m`, `thickness_m` and `cells` in X and Y. A cell splits into two linear triangles. Edges called left, right, bottom and top may each be assigned an ideal equipotential terminal. Omitted edges are insulated. Labels shared between sheets intentionally tie nodes, including across disconnected pieces. Coincident coordinates alone never create a connection. A common `rho_ohm_m` sets the resistivity of all sheets and plated barrels.

A via joins two sheet terminals through either explicit `resistance_ohm` or `length_m`, `finished_hole_m` and radial `plating_m`. With finished diameter D and plating p, the barrel cross section is πp(D+p). Vias connect on the copper side of any series resistance in `contact_ohm`. In the example the auxiliary layer draws approximately 1.631 A of the 5 A load through two barrels. Both power paths share end contacts. Full-width electrodes in this example idealize the landing geometry. Use a board study for localized landing rings.

For a custom conforming mesh call the solver directly.

```python
from emlab.dc import solve_mesh

result = solve_mesh(nodes, triangles, vias, terminals, spec)
```

- `nodes` holds pairs of X and Y coordinates in metres. All nodes must be referenced by triangles.
- `triangles` holds (i, j, k, thickness_m) with zero-based indices in either winding order. Duplicate vertices across layers have separate indices. Shared edges must have matching nodes.
- `terminals` maps each named electrode to its mesh node indices. Electrode groups must be disjoint.
- `vias` holds (from, to, resistance_ohm, name). Endpoints can be node indices or terminal names. The fourth entry is optional.
- `spec` uses the same source, loads, resistivity, optional contact resistances and fields flag as the rectangular example.

Alternatively pass nodes, triangles and terminals in the JSON study in place of sheets. JSON vias use the named records in the example. No remeshing or overlap detection occurs for explicit triangles. The caller must supply conforming geometry. The solver checks for invalid nodes and degenerate triangles, reversed or open load paths and metallic shorts between the source terminals.

## Numerical limits

The DC worker assembles the sparse sheet stiffness integral of thickness times conductivity times the inner product of basis gradients. Tied electrodes share a voltage unknown. Via and contact conductances contribute two-terminal circuit stamps. The source fixes the positive and reference voltages. Current injections at the load terminals impose the remaining conditions. Insulated edges have zero normal flux.

The checks compare nodal current residuals and source currents with total load current, and compare net power error with nominal supply power. Errors above 1e-6 produce a warning. These checks catch equilibrium failures. Geometry accuracy requires a separate refinement sweep. Decrease mesh pitch or increase cell counts twice and compare load drop, via sharing and total loss. The test suite also verifies an irregular mixed-winding mesh, isolated islands and an analytic parallel-resistor case.

The model assumes an isothermal conductor, uniform through-thickness sheet fields and purely resistive barrels. It supports one ideal voltage source and fixed-current loads with explicit returns. It cannot predict voltage-dependent regulator behavior, through-thickness crowding, RF loss or thermal feedback. A nonpositive load voltage is flagged because the fixed-current operating point may be physically impossible. Pointwise values at ideal sharp corners can grow with refinement. Avoid qualifying a design on a single peak element.
