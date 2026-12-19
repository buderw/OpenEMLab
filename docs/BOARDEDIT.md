# Scripted board geometry

Run the [four-layer example](../examples/boardedit.json) from the repository root.

```powershell
python -m emlab boardedit examples/boardedit.json -o runs/boardedit
```

Open `report.html` and select two endpoint or drill markers to read planar distance and signed X and Y offsets. Keyboard users can tab between markers and press Enter. The SVG superimposes all layers. Coincident endpoints have the same planar reading. The summary includes the shortest same-layer copper gap for each pair of nets, straight track length, change in length, operation list, resulting pad diameters and physical connectivity.

The validated simulation copy is `edited.kicad_pcb`. The editor reads either a `board` path or a `create` block. For example, this study edits the first straight segment in an existing synthetic board.

```json
{
  "board": "examples/board_pair.kicad_pcb",
  "clearance_mm": 0.12,
  "operations": [
    {"op":"segment","id":1,"width_mm":0.25,"start_mm":[9,10]}
  ]
}
```

## Input conventions

- To create a coupon, specify a rectangular `size_mm` from the origin, unique net names, an even number of copper foils in `foil_mm`, and one dielectric per gap. Supply each dielectric's `thickness_mm`, `er` and `tan_delta`. Keep separate material and roughness studies for frequency-dependent properties.
- Define named `frames` with `origin_mm` and `angle_deg`. The angle rotates local +X toward board +Y before translation, clockwise when Y points down. Coordinates are rounded to a nanometre. Feature placement defaults to the global board frame.
- A `route` appends connected straight segments through `points_mm` with one `net`, `layer` and `width_mm`. A `segment` changes `start_mm`, `end_mm` or `width_mm` without moving attached objects.
- A `via` creates a round through via at `at_mm` with `net`, `size_mm` and `drill_mm`. A `padstack` changes `drill_mm` or replaces `lands_mm`. The latter maps every copper layer within the drill span to its pad diameter. Set zero for a removed inner pad. Retain both end lands.
- IDs start at one and follow file order separately for straight segments and vias. New features are available to later operations immediately. Check IDs after editing the source.

## Boundaries

Use a single rectangular Edge.Cuts outline and numbered named nets. The editor reparses the output through the project board reader, checks the copper outline, net separation, overlapping plated drills and connectivity, and rejects split nets and unresolved terminals. Zone fills stay fixed. Clearance checks use resolved same-layer copper. The checks omit fabrication tolerances, mechanical clearances, electrical intent and vendor-specific routing rules. Run the originating CAD system's checks before fabrication. Preserve the original design and use the output as a simulation copy.
