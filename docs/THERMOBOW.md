# Cooling and thermal bow

Run `python -m emlab thermobow examples/thermobow.json -o runs/thermobow`. The example couples a shallow airflow calculation to an assembly with a board, a die attach layer and a die. The offline report plots temperatures, stress and bow. The summary records heater temperatures and axial force and bending moment residuals.

## Setup

* Supply the existing `airflow` study inline. Enter stack layers from bottom to top. The board inherits the thickness, in-plane conductivity, dimensions and base temperature field from airflow. Specify modulus in GPa and expansion coefficient in ppm/K on every layer.
* Enter `mm` thickness and through-plane `k_W_mK` for each overlying layer. Optional `bounds` are [x0, y0, x1, y1] in cell indices with the high endpoints excluded. Layers stack directly on the preceding material present at each cell. Omission covers the entire grid.
* Assign each airflow heater by name to exactly one layer via `heaters`. Power enters the upper face of that layer. Each cell passes all power downward into the board through the layers below the source. The board heater field is solved once. Additional drop across each overlying layer is power times thickness divided by conductivity and cell area.
* Enter a common `stress_free_C`. At each x station the strip solver integrates stress across the full width and through all layer thicknesses. It uses an axial strain linear in height, a linear temperature profile in each layer and zero net axial force and bending moment. Positive curvature denotes increasing strain toward the upper surface. The integrated bow is measured relative to the line joining the two ends. Peak magnitude includes turning points within cells. The x-coordinate is measured along the airflow axis.

## Scope and checks

The board temperature is constant through its thickness. Above the board the model neglects lateral spreading, contact resistance and direct heat rejection into air. Add the correct airflow restrictions separately. Elastic coupling uses a free strip with one curvature per station and a common strain field across the width. It omits fixture loads, transverse bending, twist, local edge stress, viscoelasticity, joint fatigue and two-way feedback into the flow. Compare mesh refinements with consistent physical source areas. The synthetic test suite verifies free thermal expansion and a uniform bilayer with an analytic curvature.
