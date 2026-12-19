# Cadence Allegro interchange

Choose a path based on what you need to verify. OpenEMLab has no native
Allegro binary decoder. The SKILL route exporter below is experimental.
The Python importer is tested on synthetic data. The exporter has not
been executed inside Allegro or verified against a production board.

## Getting layout geometry from a .brd

* **Optional PyEDB adapter.** Open a staging copy of a board or AEDB project and inspect the resulting net list with the [EDB bridge](EDBBRIDGE.md). Native translation needs installed vendor tools and remains unverified here.

* **KiCad 10 bridge.** In the PCB Editor use File → Import → Non-KiCad Board
  File, choose the Allegro board, review layer mappings and save a new
  `.kicad_pcb` copy. Review the import log, padstacks, drill spans, pin
  connectivity, custom pads, negative planes, actual zone fills and layer
  stack before simulation. Compare dimensions and copper areas against
  Allegro. A successful save does not establish equivalent electrical
  geometry. The [OpenEMLab reader](BOARD.md) has additional restrictions.
* **Manufacturing exports.** In Allegro use File → Export → IPC2581 and
  choose C. See [Cadence's export guide](https://community.cadence.com/cadence_blogs_8/b/pcb/posts/ipc-2581-pcb)
  and compare with the [IPC reader's subset](IPC.md). Alternatively check
  the [ODB++ reader](ODB.md) against your job. Compare net names, vias,
  stackup and geometry before any electrical analysis.
* **Extracted networks.** For complex connector breakouts, export the
  characterized PCB section as single-ended Touchstone. Use the
  [eight-pair guide](OSFP.md) to cascade it with an independently mapped
  connector. Record exactly which launches each file includes.
* **Straight traces or pin inventory.** For a narrow export from an open
  Allegro session, try the read-only route script below. It never exports
  the complete board or reference copper.

### Feasibility of direct binary support

Cadence describes its [proprietary database and AXL access](https://community.cadence.com/cadence_blogs_8/b/pcb/posts/cadence-allegro-skill-database-objects).
The most promising open-source conversion path is the
[KiCad 10 importer](https://www.kicad.org/blog/2026/02/Three-New-Importers-in-KiCad-10-Allegro-PADS-and-gEDA/).
Its release article states Allegro 16 through 23, while the
[developer format notes](https://dev-docs.kicad.org/en/import-formats/allegro/)
describe 16.0 through 17.5. Verify the exact pair of tool versions. KiCad's
[PCB Editor manual](https://docs.kicad.org/10.0/en/pcbnew/pcbnew.html)
lists Allegro, while the [CLI import options](https://docs.kicad.org/10.0/en/cli/cli.html)
do not explicitly list an Allegro format argument. Test a specific installed
build and compare its output to an independently checked coupon before
automating conversion. No native or CLI conversion was tested here.

## Try a synthetic route export

Run from the repository root after installation.

```powershell
python -m emlab allegro examples/allegro.json -o runs/allegro-check
```

The [example job](../examples/allegro.json) reads a
[synthetic route exchange](../examples/allegro.csv) with 16 traces and
32 endpoint pin records. Confirm a length of 45 mm, width of 0.16 mm,
differential gap of 0.18 mm and inter-pair gap of 0.36 mm. Inspect
`paths.csv`, `report.html` and `summary.json`. To run an eight-pair
study, copy [the example](../examples/osfp.json) into `runs/` and change
the first section's board to `runs/allegro-check/imported.kicad_pcb`.
The constructed return plane and example connector are both assumptions.

## Export from Allegro

Review [bridges/allegro.il](../bridges/allegro.il) with your CAD team
and start on a disposable known coupon. In the Allegro command console
adjust both absolute paths and supply the exact case-sensitive net names.

```text
skill load("C:/projects/OpenEMLab/bridges/allegro.il")
skill oemlExport("C:/projects/OpenEMLab/runs/my_routes.csv" list("TX1_P" "TX1_N"))
```

Use an existing folder and a fresh output name. The script scans selected
net branches, emits straight segment endpoints and widths, component pin
labels and locations, and flags other objects. It makes no edits to the
board. If the exporter raises an error, discard the incomplete output.
The Python side requires a matching record count footer. Cross-check
against the source board because that count cannot detect objects missed
by the exporter. Check the AXL accessors on the installed version, especially
path segment types, pin ownership, width, layer and design units. See the
Cadence community discussions of [path endpoints](https://community.cadence.com/cadence_technology_forums/pcb-design/f/allegro-x-scripting-skill/57057/coordinates-of-the-ends-of-a-cline-in-skill)
and [net traversal](https://community.cadence.com/cadence_technology_forums/pcb-design/f/allegro-x-scripting-skill/42696/how-to-extract-segment-length-info-from-constraint-information-in-skill).

### Inventory first

Save this as `runs/allegro-inventory.json`.

```json
{"file":"runs/my_routes.csv","mode":"inventory"}
```

Run `python -m emlab allegro runs/allegro-inventory.json -o runs/inventory`.
Compare the exported net list and pins against the layout. Lengths sum
only straight segments, including all branches. Unexported nets are
absent. Unsupported objects such as vias, shapes and arcs appear as flags.
The inventory never generates simulation copper.

### Coupon generation

Copy the synthetic job and replace every example value. Supply exactly
the exported signal nets grouped into 1 to 16 ordered P/N pairs, the
original layer string, reference name, both copper thicknesses, dielectric
height, Dk and Df. The dimensions in JSON are always in mm. Set
`assume_solid_plane` to true only after independently verifying a continuous
return across the coupon. Conversion constructs a two-layer microstrip
model with signal on F.Cu, an idealized rectangular B.Cu reference area,
and a synthetic board outline. No check of source reference coverage is
possible from this exchange. Never use this model for manufacturing.

Each trace must be straight with a common width, direction, layer and
aligned endpoints. Multiple pairs require uniform spacing in physical
order. Pins may be present at route ends as labels only. Pad metal, vias,
coplanar copper, neighboring nets, connectors, mask and launches are
excluded. Plated endpoints and internal stripline traces require a
different model. Width transitions, unsupported object records, interior
pins, shorts, extra or missing signals, and incomplete files fail import.

### File convention

UTF-8 CSV begins with `OpenEMLab,1,mils` or another supported unit
(mm, millimeters, inches or microns). Records are `line,net,layer,width,x1,y1,x2,y2`,
`pin,net,refdes,pin_number,x,y`, or `unsupported,net,object_type`.
Terminate with `end,N` where N counts the data rows only. Coordinates
are converted to mm, rounded to a nanometre and Y is inverted. The
original datum is retained. Double quotes and backslashes inside labels
are unsupported. Keep proprietary exports under ignored `runs/`.
