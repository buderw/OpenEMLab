# From fabrication files to a 3D via model

For a Cadence design, start with an [IPC-2581C export](IPC.md) containing named nets,
stackup, drilled spans, pad definitions and filled copper. Keep the fabricator's
drill table and stack drawing for a cross-check. For Gerber, supply **named X2
copper, the plated and unplated drill jobs, and stackup data**. Copper artwork
alone cannot distinguish an undrilled pad from a blind via or determine fill,
plating thickness, taper or residual stub length.

## Run the synthetic examples

Run from the repository root and choose fresh output directories.

```powershell
python -m emlab.boardflow examples/ipc_stacked.json -o runs/inspect_ipc --plan-only
python -m emlab.boardflow examples/ipc_stacked.json -o runs/solve_ipc
python -m emlab.boardflow examples/gerber_vias.json -o runs/solve_pth
python -m emlab.boardflow examples/gerber_stacked.json -o runs/solve_stack
```

These jobs cover [IPC stacked vias](../examples/ipc_stacked.json), a
[Gerber through transition](../examples/gerber_vias.json) with an omitted
middle land, and a [Gerber stacked transition](../examples/gerber_stacked.json)
with two drill spans and solid copper fills. The synthetic stacked Gerber
case intentionally uses the same drill coordinates on both spans.

1. Check `import/via_inventory.json` for layer mapping, net, original drill diameter,
   through/blind/buried classification, per-layer lands, omitted lands and shared
   stack connections. This inventory describes the import before simulation overrides.
   The internal board reverses source Y. Check the datum and the first few centers.
2. Check `import/connectivity.json` for split nets and unresolved terminals.
   Inspect `route_plan.json` for ordered signal paths and the effective 3D windows.
   The preview checks geometry without performing field solves.
3. Check `report.html` and `channel.s4p` after solving. Compare mesh, ports and
   material sensitivity against a reference. Passing the geometry checks cannot
   establish agreement with measured S-parameters.

For import alone use `python -m emlab gerber job.json -o runs/import` or
`python -m emlab ipc job.json -o runs/import` with the nested board object as
the job. These commands also write `via_inventory.json` and `imported.kicad_pcb`
directly in the output directory. For a manually bounded Maxwell window use
the same board object in a [cutout](CUTOUT.md) job. This avoids the
[automatic routing restrictions](BOARDFLOW.md).

## Excellon and Gerber

Add a `drills` list to the Gerber board object. Name the start and end copper
layers as they appear in the source stack. Provide a separate entry per span.

```json
{
  "drills": [
    {
      "file": "examples/via_import/vias.drl",
      "layers": ["TOP", "BOT"],
      "plated": true,
      "tools": {"1": {"finished_mm": 0.20}}
    }
  ]
}
```

For each tool, the diameter defaults to the Excellon tool diameter. Use
`finished_mm` when the specified bore after plating differs. Tool keys omit
leading zeros. `plated` is mandatory on the job or each tool. A tool can also
supply a verified `net` and a source-layer `pad_diameters_mm` map when circular
flashes are absent. A declared pad must fit inside same-net artwork. Separate
tools or files are needed for different overrides. Missing internal flashes
are treated as omitted lands only where the bore clears all copper.

The parser accepts round absolute hits, decimal metric or inch coordinates,
modal axes and declared fixed precision. For example, use `"digits":[3,3]`
and `"suppression":"leading"` for six-digit millimetre coordinates with three
fractional digits and omitted leading zeros. Verify the drill format before use.
Incremental routing, slots, repeats and ambiguous coordinates fail. Check the
[X2 artwork subset](BOARD_SYSTEMS.md). A clear operation that clips a stroke
may prevent recovery of the centerline needed for automatic tracing.

## Controlled-depth drilling

In a boardflow job or a cutout with embedded IPC or Gerber source, add
`backdrill_files` at the job root. Use the source layer names and drill
coordinates before Y reversal. The fabricator must provide the physical stop
and residual stub. A drill file supplies the diameter and centers.

```json
{
  "backdrill_files": [
    {"file":"fab/top.drl","from_layer":"TOP","stop_layer":"P1","stub_mm":0.04},
    {"file":"fab/bottom.drl","from_layer":"BOTTOM","stop_layer":"P2","stub_mm":0.02}
  ]
}
```

Each hit must match a unique via on that span. A stop requires a retained land.
The solver checks opposing stops and stub lengths. For manual settings use
[via_padstacks](PADSTACKS.md). Check the actual etched lands and remaining
isolated rings. Do not combine controlled-depth files and manual drills for
the same barrel.

## Fill, caps and taper

Set `via_models` inside `window` for boardflow or at the top level for cutout.
Use the names in the import inventory and the converted copper layer names.
Recheck names whenever the export changes.

```json
{
  "via_models": {
    "via1": {"fill":"copper","diameters_mm":[0.24,0.14]},
    "via2": {"fill":"resin","er":3.1,"tan_delta":0.015,"cap_layers":["F.Cu"]}
  }
}
```

- Default barrels are air-filled conductive walls. Copper fills eliminate the
  internal field degrees of freedom. Resin uses a specified constant permittivity
  and loss tangent. Caps use zero-thickness conductive faces on retained end lands.
- Taper diameters run from the upper to the lower end of the via span. The
  larger value must equal the imported drill. The extruded solver contracts the
  bore mesh linearly with depth and checks element orientation. Change XY
  pitch or use a finer bore polygon if a taper inverts cells.
- These material settings require an intact barrel and a full sheet stack.
  Gmsh supports straight filled barrels. Tapers require fixed extruded meshes.
  Plating loss remains a surface correction. No process variation is inferred.
- Coincident stacked sections need matching bores and shared lands. IPC stacked
  records currently require consecutive adjacent spans and explicit circular
  lands without padstack references. A circular VIA with an outer PinRef can
  retain its surface contact. Check cap and fill data for via-in-pad designs.
- Nonplated through holes inside a window require clearance to copper.
  Unsupported cases include mismatched stack bores, arbitrary plated slots,
  offset drilling, netless artwork and automatic inference of fabrication processes.
  DC and thermal tools have their own limits. These fill and taper models apply
  to the 3D Maxwell solve.
