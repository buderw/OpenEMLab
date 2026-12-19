# Material stack transfer and press planning

Run the [six-layer demo](../examples/buildup.json) from the repository root.

```powershell
python -m emlab buildup examples/buildup.json -o runs/buildup
```

Inspect the top-to-bottom stack in `stackup.csv`, the press tree and drill checks in `summary.json`, and the layer depths in `report.html`. Without a destination board, the study generates a synthetic differential microstrip coupon in `buildup.kicad_pcb`. It extracts the first dielectric using the SI route reader to verify material transfer. The other internal layers describe the stack only. The coupon has no drilled features.

## Inputs

Use either `file` with a [neutral CSV](../examples/buildup.csv) or `layers` with equivalent JSON objects. The CSV can come from the IPC importer's `stackup.csv`. Check that all materials have numeric properties and that each dielectric describes the intended bonding method. Translate vendor exports to these columns before use.

* `source` identifies each row uniquely. Drill endpoints use copper source names.
* `kind` alternates copper with core or prepreg. Supply 2 to 32 copper foils, with an even count. Optional `layer` entries follow KiCad order using F.Cu, In1.Cu, subsequent internal layers and B.Cu. Dielectrics use dielectric 1, dielectric 2 and so on.
* `thickness_mm` gives the finished thickness. Add `er` and `tan_delta` for every dielectric. The optional `reference_hz` documents the material reference frequency. Properties are held constant by default.
* To transfer onto an existing board, specify a `board` path. Copper layer order must match. The output copy replaces the entire saved stack definition and general thickness. Use simple stacks without solder masks, special stack metadata, or additional surface layers. Verify via depths, routing constraints and geometry afterward. Existing drill features are independent of the planned spans.

## Sequence assumptions

A core arrives as an already bonded copper pair. A free foil or core is available in round zero. Each press joins two to `max_inputs` contiguous subassemblies, with separate press capacity available for independent branches. Dynamic programming minimizes the number of sequential rounds. Supply a capacity between two and four.

Each requested `drills` item requires a dedicated assembled span, ordered from top to bottom. Drill after assembly of that span and before enclosing it. Nested or disjoint mandatory subassemblies are possible. Crossing intervals, including those that share just one copper endpoint, are rejected. The aspect ratio uses full subassembly thickness divided by the requested drill diameter. Compare it to the user-provided `max_aspect`. Failures remain in the report.

For the example, drill the factory core at round zero, join the two inner cores in round one, then join the outer foils to that assembly in round two. Reducing the press capacity to two requires a third round. Confirm these assumptions with the fabricator. This model omits resin flow, foil balance, laser or controlled-depth drilling, registration, material compatibility, and simultaneous bonding constraints beyond the input capacity.
