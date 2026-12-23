# IPC-2581C board import

Run `python -m emlab ipc examples/ipc.json -o runs/ipc` from the project root. This study converts one flat board with explicitly drawn copper to the geometry subset consumed by OpenEMLab's [KiCad reader](BOARD.md). Use the generated `imported.kicad_pcb` for simulations. The conversion produces simulation geometry only. Do not send these files for fabrication or assume that refilling zones in a layout editor preserves the intended copper.

The synthetic [planar](../examples/plane.xml) and [via board](../examples/ipc_vias.xml) fixtures were checked against [KiCad's IPC-2581C schema](https://github.com/KiCad/kicad-source-mirror/blob/master/qa/data/pcbnew/ipc2581/IPC-2581C.xsd). The importer does its own subset checks and does not run the full schema validator. See also the [KiCad IPC-2581 exporter](https://docs.kicad.org/doxygen/pcb__io__ipc2581_8cpp_source.html) for context. Complete CAD exports commonly use features outside this subset.

See [via import and modeling](VIA_IMPORT.md) for controlled-depth drills, stacked via geometry and explicit full-wave fill and taper settings.

## Import a board with connector pads and plated vias

From [Allegro PCB Editor](https://community.cadence.com/cadence_blogs_8/b/pcb/posts/ipc-2581-pcb), use File → Export → IPC2581 and choose revision C. Include physical nets, conductor artwork, drill spans, component pins and the ordered stack. Start with a small test coupon. This path has been tested with synthetic XML. Native Allegro .brd and arbitrary vendor exports have not been validated here.

Try the supplied two-layer power path from the project root.

```powershell
python -m emlab ipc examples/ipc_vias.json -o runs/ipc_vias
python -m emlab board examples/ipc_vias_dc.json -o runs/ipc_vias_dc --fields
```

Check `runs/ipc_vias/summary.json` for two components, four surface pads, two plated vias and one nonplated hole. Confirm pin names and the Y-reversed coordinates against your layout. J1.1 and J1.2 drive the supply and return. J2.1 and J2.2 load the opposite side. The [DC job](../examples/ipc_vias_dc.json) uses a 5 A load and assumes 25 µm plating. Its nominal 0.25 mm mesh gives about 241 mV loop drop. This is a regression fixture. Refine the mesh and verify contacts before interpreting actual hardware.

For a tetrahedral mesh use the following in a `solid` study. Supply actual wall plating separately from nominal finished bore diameter.

```json
{"board":"runs/ipc_vias/imported.kicad_pcb","mesh_only":true,"mesh_mm":0.4,"plating_mm":0.025}
```

## Planar example and checks

The two traces each run 26 mm. Their nominal width is 0.22 mm and edge gap is 0.18 mm. The 29 Ã— 9 mm plane contains a 2 Ã— 1 mm opening, leaving 259 mmÂ² of reference copper. Each net and layer is rebuilt through the internal board reader and compared against the XML geometry. The import checks net and layer identities, connected polygon counts and symmetric difference in area. It rejects cross-net shorts, copper outside the profile, and differences exceeding the larger of 0.001% of source area and one grid pitch times perimeter. The CSV records stack order, dimensions and supplied dielectric properties.

After conversion, save one of these studies and run it with the command indicated.

For a `route` study extracting the two traces over their adjacent plane, use

```json
{"board":"runs/ipc/imported.kicad_pcb","nets":["DP+","DP-"],"reference_net":"GND","points":101}
```

For a `solid` study meshing all three nets, use

```json
{"board":"runs/ipc/imported.kicad_pcb","mesh_only":true,"mesh_mm":1.0}
```

This planar fixture has no pads. For a loaded example, use the via board above.

## Accepted data

* UTF-8 XML with IPC-2581 revision C, the standard namespace, one board step, a zero datum, and a closed profile with straight or circular edges. Coordinates convert to millimetres, with the Y axis reversed for the internal board frame. CadHeader and line dictionary units support millimetres, inches and microns.
* A single ordered stackup group with alternating copper and dielectric layers. Layers use positive polarity except for explicitly mapped negative planes. The stack and group thicknesses must match the layer sum. Sequence numbers, if present, must follow document order. One dielectric ply per gap. Assign Dk and loss tangent in the [study JSON](../examples/ipc.json) using original layer names. Study entries take precedence over supported XML dielectric specifications. Missing values must be supplied before dielectric analysis.
* Named positive copper sets with one solid round-ended Line or Arc or a filled Contour per Features record. Widths can be inline or referenced through DictionaryLineDesc. Optional Location translates that geometry. Polygon and Cutout rings use PolyBegin followed by PolyStepSegment records ending at the starting coordinate. Contours with openings become adjacent filled triangles to preserve holes.
* Components retain refDes, part, location, layer and rotation in summary metadata. Pads use absolute layer artwork coordinates. Provide an explicit PinRef on each component Pad. Circular and centered rectangular lands support rotation, inline shapes and DictionaryStandard references. Component names and pin nets must match any supplied LogicalNet PinRef records. Package drawings do not create missing pads.
* Define a DRILL layer outside the stack with a Span between conductor layers. Supply explicit circular Hole records and matching Pad artwork on the plated span. For a missing internal via pad, a unique centered circular or rectangular ANTIPAD definition on that layer clears filled pours and omits the land. The [four-layer example](../examples/antipads.json) demonstrates this case. Tracks and pads intersecting the clearance are rejected. Sheet DC spans skipped lands using the full retained-land separation. Unpinned circular lands become vias with separately checked per-layer diameters. Named through pins require a uniform stack. Named through pins need PLATED through holes. Nonplated holes must be unnetted through drills. Referenced PadStackDef records require regular centered lands matching the artwork. A stack definition alone cannot instantiate a hole. Drills are subtracted before area checks.
* Positive SILKSCREEN, SOLDERMASK, SOLDERPASTE, PASTEMASK, LEGEND, DOCUMENT and COURTYARD layers outside the stack are listed as ignored. Their geometry and dielectric effects are excluded.
* Unsupported features include slotted or offset drills, automatic cap detection, thermal definitions, offset, rotated or irregular antipads, mirroring, negative layers outside the subset below, step repeats, panelization and nested stackups. Unsupported physical geometry on required layers fails the study. Check the resulting lands, return paths, dielectric inputs, drill plating and pin continuity against the source before simulation. This adapter does not reconstruct package bodies, BOM properties or logical routing from package templates.

## Internal via clearances

Run `python -m emlab ipc examples/ipc_extended.json -o runs/ipc_extended` for the [four-layer mixed-padstack example](../examples/ipc_extended.xml). Review the `antipads` and `copper` arrays in summary.json. The synthetic design places one rectangular clearance in the first reference pour and one circular clearance in the second. Each pour should contain one island with three enclosed holes including the mounting hole and its own connected via bore. The other-net land on the first internal layer remains a separate annulus. The second internal layer omits that foreign land.

* With a REGULAR definition, matching explicit circular via artwork and ANTIPAD on one layer, the importer clears other nets' pours and preserves the same-net connection. Check this interpretation against the source system. Use explicit artwork cutouts for intended same-net isolation.
* An internal layer carrying only ANTIPAD requires no pad artwork and clears every pour. A missing pad where REGULAR is declared is an error.
* Use a centered, unrotated Circle or RectCenter clearance larger than both the retained land and bore. Each pad use may occur only once per layer in a stack. Clearances extending outside the internal drill span or intersecting excluded traces or pads fail the import.

Each copper record includes the connected polygon count, interior ring count and sum of interior ring areas in square millimeters. These are per net and layer. Other nets may occupy those openings. The enclosed areas include bores and do not subtract separate islands inside a ring. Check imported geometry and connectivity independently before applying this synthetic workflow to production data.

## One-step board studies

The CLI accepts a board object in layout, board, solid, route, autopair,
cutout, audit and rules jobs. For example, replace the KiCad path with
`"board": {"format":"ipc","file":"examples/ipc_materials.xml"}`.
For the planar ODB++ subset, use `"format":"odb"` and include the file
and stackup from [the ODB++ example](../examples/odb.json) inside the
board object. Each solver still requires suitable terminals and geometry.
The one-step workflow uses the imported stack and padstacks. To change
them explicitly, run the import first and inspect the converted board.

Run `python -m emlab solid examples/ipc_heat.json -o runs/ipc_heat`.
The [synthetic IPC material fixture](../examples/ipc_materials.xml) was
checked against the linked IPC-2581C schema. Its plated supply and return
paths connect J1 and J2. The example solves a 1 A load with copper
resistivity feedback and fixed-temperature terminals at 25 C. The 0.25 mm
mesh gives 50.61 mV of loop drop and a 33.89 C peak. At 0.125 mm the
results are 50.64 mV and 33.90 C. These are numerical checks. Effective
surface cooling omits board dielectric heat conduction and airflow.

The job keeps import_report.html, import_summary.json, stackup.csv,
connectivity.json and imported.kicad_pcb alongside the solver outputs.
The manifest hashes the original input. Imported coordinates follow the
Y reversal described above.

## Dielectric provenance

A dielectric Layer or StackupLayer may reference CadHeader Spec records
using SpecRef. The importer reads numeric Dielectric properties of type
DIELECTRIC_CONSTANT and LOSS_TANGENT. Each must supply a single value,
either both unreferenced or both referenced to the same frequency in Hz.
Only loss tangent accepts PERCENT. The importer records the frequency
and source per ply. Select wideband dispersion explicitly when appropriate.
The property frequency by itself does not select a dispersion model.
Use a complete study override for conflicting or frequency-dependent
tables. No foil texture or thermal conductivity is inferred from Dk or Df.

## Negative plane artwork

Run `python -m emlab ipc examples/ipc_negative.json -o runs/ipc_negative` to import a [negative image](../examples/ipc_negative.xml) of the [positive planar coupon](../examples/plane.xml). The synthetic XML passed the IPC-2581C schema check. The regression compares the two imported ground polygons including the position of the void.

Set `"negative_planes": {"BOTTOM": "GND"}` in the study, using the source layer name and the intended copper net. Every mapped layer must declare PLANE and NEGATIVE. Each positive-polarity Set on that layer supplies exclusion artwork. Its net may be absent or match the mapping. The importer requires at least one exclusion and combines all exclusions before subtracting them from the closed board profile. A Cutout in an exclusion leaves copper unless another exclusion removes it. Supply explicit edge clearances. Copper otherwise extends to the profile.

Review the negative_planes table in summary.json. This fixture starts with 300 square mm and excludes a 39 square mm perimeter and a 2 square mm rectangular opening. Compare the resulting 259 square mm against the final copper inventory, which also accounts for padstack clearances and drilling. Verify all inferred connections with the source artwork. The negative subset rejects electrical pads, negative sets and conflicting net names on the inverted layer. A via crossing it requires an explicit antipad-only definition to omit the land. Export positive artwork where retained lands or thermal reliefs are needed.

## Repeated copper and clearance flashes

Run `python -m emlab ipc examples/ipc_clearances.json -o runs/ipc_clearances`. This [synthetic example](../examples/ipc_clearances.xml) uses two locations for one circular dictionary primitive, a rotated rectangle and a round-ended connecting stroke. The flashes and stroke overlap. Their union leaves one ground island with three enclosed voids and approximately 255.15 square mm of copper. The importer records the number of contours, flashes and strokes separately.

Inside Features, use a filled Circle, RectCenter or StandardPrimitiveRef and explicit Location elements. Rotation is supported without scaling or mirroring. On positive layers these create copper polygons without component pins or drill associations. On a mapped negative plane these shapes, Line and Arc strokes remove copper. A clearance stroke never becomes a routed signal. Verify the imported area and island counts against the source before proceeding.
