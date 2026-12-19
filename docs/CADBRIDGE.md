# Planar CAD import and mask cleanup

Run the [synthetic study](../examples/cadbridge.json) from the repository root.

```powershell
python -m emlab cadbridge examples/cadbridge.json -o runs/cadbridge
```

The [DXF example](../examples/cadbridge.dxf) places two copies of a pad block, one rotated through 90 degrees. The cleanup removes an isolated disk and fills a small opening in an independent plane. The final areas are 4 and 10 square millimeters respectively.

## Inputs

Set `file` to a local path. Supported subsets are deliberately narrow.

* ASCII DXF in UTF-8 supports closed straight zero-width LWPOLYLINE contours, filled CIRCLE disks approximated with 256 edges, and INSERT references to zero-base BLOCK definitions. Nested translations and rotations are supported. Layer 0 inside blocks inherits the insertion layer. Use model space with planar coordinates, exact block name spelling and unit scale. The reader recognizes inch, foot, millimeter, centimeter, meter and micrometer values of `$INSUNITS`. Set positive `mm_per_unit` for unitless files. Remove annotation entities and convert arcs, lines and splines to closed polygons before import.
* Binary GDSII (`.gds` or `.gdsii`) supports simple BOUNDARY polygons and translated or rotated SREF instances. Layers use the `layer/datatype` pair. UNITS sets database length. Supply the cell name in `top` to extract a specific hierarchy or resolve multiple roots. Convert paths, mirrored or scaled instances, arrays, text and properties before import. Stream support is limited to the basic record set in the [binary test fixture](../tests/test_cadbridge.py).

The reader flattens up to 100,000 expanded entities with up to 48 hierarchy levels. Use trusted exports. This importer does not validate the entire file grammar.

## Output and audit

The importer treats each closed contour as a positive filled region, unions overlapping geometry on each layer and leaves different layers independent. A nested closed contour does **not** subtract material. Represent voids with empty space between polygons. No polarity inference, physical stack, nets, materials or drill semantics are supplied.

Three optional cleanup thresholds default to zero. In order, the importer removes connected polygons below `min_island_mm2`, fills holes below `min_hole_mm2` on surviving polygons and applies topology-preserving simplification with tolerance `simplify_mm`. Review any change against minimum spacing and intended isolation before using the result. Filling holes can merge conductors.

Read the layer table in `summary.json` in chart order. The `changed_mm2` value measures symmetric difference between the initial union and final mask, including both additions and removals. Inspect `planar.geojson` for polygon coordinates and layer labels. It uses GeoJSON geometry syntax with local Cartesian millimeters, unsuitable for geodetic mapping. The output represents planar geometry only. No field solution or manufacturing validation is performed.
