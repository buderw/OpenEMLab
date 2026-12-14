# IPC-2581C planar coupon import

Run `python -m emlab ipc examples/ipc.json -o runs/ipc` from the project root. This study converts one flat, unpopulated board to the geometry subset consumed by OpenEMLab's [KiCad reader](BOARD.md). Use the generated `imported.kicad_pcb` for simulations. The conversion produces simulation geometry only. Do not send these files for fabrication or assume that refilling zones in a layout editor preserves the intended copper.

The synthetic [XML fixture](../examples/plane.xml) was checked against [KiCad's IPC-2581C schema](https://github.com/KiCad/kicad-source-mirror/blob/master/qa/data/pcbnew/ipc2581/IPC-2581C.xsd). The importer does its own subset checks and does not run the full schema validator. See also the [KiCad IPC-2581 exporter](https://docs.kicad.org/doxygen/pcb__io__ipc2581_8cpp_source.html) for context. Complete CAD exports commonly use features outside this subset.

## Example and checks

The two traces each run 26 mm. Their nominal width is 0.22 mm and edge gap is 0.18 mm. The 29 × 9 mm plane contains a 2 × 1 mm opening, leaving 259 mm² of reference copper. Each net and layer is rebuilt through the internal board reader and compared against the XML geometry. The import checks net and layer identities, connected polygon counts and symmetric difference in area. It rejects cross-net shorts, copper outside the profile, and differences exceeding the larger of 0.001% of source area and one grid pitch times perimeter. The CSV records stack order, dimensions and supplied dielectric properties.

After conversion, save one of these studies and run it with the command indicated.

For a `route` study extracting the two traces over their adjacent plane, use

```json
{"board":"runs/ipc/imported.kicad_pcb","nets":["DP+","DP-"],"reference_net":"GND","points":101}
```

For a `solid` study meshing all three nets, use

```json
{"board":"runs/ipc/imported.kicad_pcb","mesh_only":true,"mesh_mm":1.0}
```

No electrical terminals are generated. A loaded DC study would also need defined pads and contacts.

## Accepted data

* UTF-8 XML with IPC-2581 revision C, the standard namespace, one board step, a zero datum, and a straight-edged closed profile. Coordinates convert to millimetres, with the Y axis reversed for the internal board frame. CadHeader and line dictionary units support millimetres, inches and microns.
* A single ordered stackup group with positive alternating copper and dielectric layers. The stack and group thicknesses must match the layer sum. Sequence numbers, if present, must follow document order. One dielectric ply per gap. Assign Dk and loss tangent in the [study JSON](../examples/ipc.json) using original layer names. Material specifications from XML are ignored. Missing values must be supplied before dielectric analysis.
* Named positive copper sets with one straight solid round-ended Line or filled Contour per Features record. Widths can be inline or referenced through DictionaryLineDesc. Optional Location translates that geometry. Polygon and Cutout rings use PolyBegin followed by PolyStepSegment records ending at the starting coordinate. Contours with openings become adjacent filled triangles to preserve holes.
* Unrecognized geometry in the supported board path fails the study. Pads, components, holes, vias, arbitrary transforms, arcs, negative layers, step repeats, panelization and nested stackups are unsupported. The study ignores non-geometry information including BOM, logistics, logical net descriptions, stack tolerances and material references. Only the physical Set net labels determine connectivity.
