# Package temperatures and board cooling

Select **Junctions and shared heatsink** in the workbench or run both examples
from the project root.

```powershell
python -m emlab solid examples/assembly_heat.json -o runs/assembly_heat
python -m benchmarks.assembly_cooling
```

The [study](../examples/assembly_heat.json) imports a synthetic board,
applies two device powers and joins both devices to one sink. The
[board solver](THERMAL.md) provides substrate, via and copper conduction.
The board and compact thermal nodes share one matrix. The solution can
therefore include heat flowing back from a sink or a hotter board.

## Applying mapped boundary conditions

Use the workbench CSV uploads or specify `thermal.power_map.file` and
`thermal.film_map.file`. Follow the headers and units in the example files.
CSV bounds are rectangles in the converted board XY frame in millimeters.
IPC import reverses Y. Each map supports up to 1024 named rectangles.
The mesh incorporates rectangle boundaries. Use unique names and avoid
overlap on a given side within each map.

* The [power map](../examples/board_power.csv) assigns nonnegative W/mm².
  Each rectangle creates one thermal terminal. Flux times its footprint
  area gives watts. Rectangles must avoid drills and other power sources.
  Use separate names to partition an irregular source. Without a package
  the solver distributes the watts over surface nodes by triangle area.
* The [film map](../examples/board_films.csv) supplies local convection
  coefficients in W/(m² K) and air temperatures in °C. Each zone replaces
  the corresponding top or bottom default for the covered surface. A zero
  coefficient insulates that patch. Holes contribute no film area.
  Prepare external CFD results in this rectangular format. Native CFD
  grids and solved fluid motion remain outside this workflow.
* The two maps may cover the same location. The board film stays active
  under a package unless a zero-coefficient zone masks it. Verify coverage
  and coordinate registration in the summary before interpreting results.

## Compact components

Key `thermal.packages` by source name. Supply positive `board_K_W` for
the thermal path between the junction and the footprint. Each surface
node receives its area fraction of that path's conductance. This permits
local redistribution via the isothermal junction. Supply a calibrated
network resistance appropriate for the model and mounting conditions.
Do not add another spreading resistance already present in the mesh.

An optional second path uses `case_K_W`, a named `sink` and a `tim`
object. The interface adds thickness divided by conductivity and area,
plus optional contact resistance. The conversion to K/W is
`1000 * thickness_mm / (conductivity_W_mK * area_mm2) + contact_K_W`.
The case has no separate thermal mass. A supplied `limit_C` reports
steady junction margin. Negative margin means the specified limit is
exceeded. For transient operation each junction and sink needs positive
`capacity_J_K`. A steady DC feedback study also accepts these links.
Transient electrical feedback remains unsupported.

Each entry in `thermal.heatsinks` must be used. Select exactly one model.

| Setting | Physical assumptions |
|---|---|
| `ambient_K_W` | Fixed base-to-ambient resistance at the global reference temperature. |
| `plate_fins` | Isothermal base, straight thin rectangular fins, uniform specified film coefficient, corrected tip length, no narrow-edge loss. Width spans the fin array and depth runs along the fins. |
| `cold_plate` | Isothermal wall with constant fluid capacity rate C equal to flow times specific heat. Effective conductance is C times (1 − exp(−UA/C)) to the supplied inlet temperature. |

See the [benchmark settings](../benchmarks/assembly_cooling.py) for the
geometry and liquid input keys. For the fins we use the [straight-fin
efficiency relation](https://courses.washington.edu/mengr503/Fins_Incropera.pdf#page=15)
with corrected height and include exposed base area. The model takes the
film coefficient as an input. It cannot predict pressure drop or how fin
spacing changes the air velocity. The liquid model takes UA and mass flow
as inputs and reports outlet temperature by energy balance.

## Inspecting results

* Open report.html for the board field and temperatures.html for transient
  curves. A footprint peak and a junction temperature are different quantities.
* components.csv records footprint, case and junction temperatures, margins
  and heat split. thermal_terminals.csv maps each footprint to zero-based
  laminate.vtu nodes with normalized area weights.
* thermal.csv contains the board peak, the temperature at the steady hotspot,
  and time histories for each junction and shared sink. summary.json records
  energy stored and transferred through films, clamps and sinks. Negative
  rejection indicates heat entering the system from a warmer reservoir.
* runs/assembly_cooling/report.html compares the 60 s transients.
  comparison.csv records steady values. All cases assume the same
  2 J/K sink capacity. The cold plate uses 22 °C coolant while the fin
  and fixed-resistance cases use 25 °C ambient.

| Synthetic 1.8 W study | U1 steady °C | U2 steady °C | Sink heat W |
|---|---:|---:|---:|
| 15 K/W reference | 56.00 | 52.66 | 1.634 |
| Plate fins | 47.34 | 43.98 | 1.685 |
| Liquid cold plate | 31.40 | 28.00 | 1.780 |

These comparisons exercise numerical coupling. They do not establish
physical accuracy for a particular package or cooling assembly.
