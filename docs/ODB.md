# ODB++ planar coupon import

Run from the repository root with the [sample settings](../examples/odb.json).

```powershell
python -m emlab odb examples/odb.json -o runs/odb
```

The [synthetic archive](../examples/coupon_odb.tgz) contains two 26 mm long
traces and a 261 mm² reference plane. Each trace is 0.22 mm wide. The
edge-to-edge gap is 0.18 mm. This is a minimal importer fixture. No
production Allegro output has been validated.

For a real coupon, copy the JSON under `runs/`. Set `file` to a local
archive. In `stackup`, alternate copper and dielectric layers in physical
order. Match copper names to the matrix rows. Supply each layer thickness
in mm and each dielectric's relative permittivity and loss tangent. The
JSON is authoritative for dielectric names, materials and thicknesses.
Confirm these against the fabrication stack. Matrix dielectric rows,
component data, documentation, mask, silk, paste and miscellaneous layers
are excluded.

## After import

Inspect `report.html`, `stackup.csv` and `summary.json` for layer mapping,
feature counts and copper areas per net and layer. Internal geometry uses
the same [planar checks as the IPC adapter](IPC.md). The importer flips Y,
reopens the generated file and compares copper areas, overlap and polygon
counts against the converted shapes. These tests cannot verify the
fabricator's material values or original CAD connectivity. Use
`imported.kicad_pcb` only for simulation.

To extract a differential pair from the example, save this as
`runs/odb-pair.json` and run
`python -m emlab route runs/odb-pair.json -o runs/odb-pair`.

```json
{"board":"runs/odb/imported.kicad_pcb","nets":["DP+","DP-"],"reference_net":"GND","points":101}
```

## Supported subset

The adapter follows the [Siemens ODB++Design Format Specification](https://odbplusplus.com/wp-content/uploads/sites/2/2024/08/odb_spec_user.pdf)
for the matrix, EDA feature references, coordinate and symbol units, and
layer features. It requires one flat board step, one matrix, one profile,
`steps/<step>/eda/data` and per-copper-layer `features` files.

* Use a ZIP, TAR or gzip-compressed TAR archive with uncompressed UTF-8 or
  ASCII text members. The job limit is 10,000 files and 128 MiB unpacked.
  Each feature file and profile must declare INCH or MM. Standard symbol
  dimensions use mils or micrometres including explicit I and M overrides.
* Use positive signal, power/ground or mixed copper layers. Each feature
  must have a single named net via EDA LYR, NET and FID records.
* Supported geometry includes round-ended straight lines, orthogonal
  square and rectangular flashes, circular flashes approximated with 256
  edges, and single-island polygon surfaces with optional holes. Rings
  must close explicitly. Flashes become copper without terminal labels.
* This subset excludes drills, vias, rout layers, curved segments,
  negative copper, user-defined symbols, step repeats, panels, compressed
  members and plated pad stacks. A typical production board requires
  further importer work. Never remove essential physical features from a
  board to force a successful import.
