# Circular via lands and backdrilling

The board importer numbers vias in file order from `via1`, before net selection.
Confirm the board hash, center, net and layer span after each layout export.
All diameters and lengths are in mm. Add this synthetic example to a board
study for a through via with a 0.30 mm nominal drill on a four-layer board.

```json
{
  "via_padstacks": {
    "via1": {
      "pad_diameters_mm": {"F.Cu": 0.65, "In1.Cu": 0, "In2.Cu": 0.6},
      "backdrill": {
        "from_layer": "B.Cu",
        "stop_layer": "In2.Cu",
        "diameter_mm": 0.7,
        "stub_mm": 0.08
      }
    }
  }
}
```

Here the plated wall crosses In1.Cu without a land. It continues 0.08 mm
past the retained In2.Cu land toward B.Cu. The larger drill enters at B.Cu.
Its diameter must exceed the nominal drill. Verify adequate clearance for
the actual plating and fabrication tolerances. The stop must be internal
to the via span. The remaining stub must end before the next copper layer
toward the entry face. A missing stub length means zero.

## How the importer resolves a land

1. Start with the via size. A KiCad `padstack` in `custom` mode supplies
   individual layer sizes. In `front_inner_back` mode `Inner` covers the inner
   board layers and `B.Cu` sets the back. Each retained diameter must exceed
   the bore. Zero removes a land while preserving the drill.
2. With `remove_unused_layers yes`, retain candidate lands intersecting
   same-net segments, arcs, pads or saved zone fills. Also retain listed
   `zone_layer_connections` and, with `keep_end_layers yes`, both span ends.
   This geometric test excludes other via lands. Refill zones first and
   supply explicit sizes where via-to-via contact or tangency is ambiguous.
   The separate `start_end_only yes` mode removes all inner lands.
3. A job's `pad_diameters_mm` overrides individual decisions, including zero.
   Layers omitted from the map keep the imported result. Copper touching a
   bare plated barrel is unsupported.
4. A single native `(backdrill (size 0.7) (layers "B.Cu" "In2.Cu"))` or a
   job backdrill removes all lands between the entry face and the stop,
   including the entry land. The importer assumes these lands are absent
   in fabrication and omits any residual isolated rings. Explicit nonzero
   lands in that interval, a missing stop land and duplicate drills fail.

The [KiCad serializer](https://github.com/KiCad/kicad-source-mirror/blob/master/pcbnew/pcb_io/kicad_sexpr/pcb_io_kicad_sexpr.cpp)
shows the native field syntax. For two concentric counterbores on a circular via, use a job override.

```json
{
  "via_padstacks": {
    "via1": {
      "backdrills": [
        {"from_layer":"F.Cu","stop_layer":"In1.Cu","diameter_mm":0.45,"stub_mm":0.04},
        {"from_layer":"B.Cu","stop_layer":"In2.Cu","diameter_mm":0.55,"stub_mm":0.08}
      ]
    }
  }
}
```

Choose distinct entry faces with the top stop above the bottom stop.
Use one drill source per via. The plural key accepts one or two drills.
Inspect `via_geometry` for the ordered `backdrills` and `tip_depths_mm`.
Use extruded or [Gmsh](LOCAL_MESH.md) sheet meshes. Nonuniform footprint padstacks and native
tertiary drilling remain unsupported.

## Inspection and limits

`Barrel.layers` preserves the original span. `plated_layers` lists layers
crossed by surviving plating and `land_layers` lists retained lands.
`pad_diameters_mm` includes zeroes. Footprint pins use their original shapes
and an empty diameter map. `Board.holes` uses the larger bore on removed
layers. `Board.copper` includes the resolved lands and drilled artwork.

Sheet and volume DC accept different retained diameters. Both reject
removed lands and backdrilling. The return stitching rule checks for lands
on both reference planes. Verify the synthetic cases headlessly with
`python -m pytest -q tests/test_padstacks.py`.
