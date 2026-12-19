# Layout to simulation

Run `python -m emlab.workbench` and visit the printed loopback address. The
workbench starts on **PCB layout explorer**. Run the preset for an eight-pair
example or select a saved KiCad board. Use the importer presets below for
other formats. Each importer generates a simulation copy in its own job
folder. Select **Inspect imported layout** after conversion.

| Input | Preset | Review before solving |
|---|---|---|
| [KiCad](BOARD.md) | PCB layout explorer | Assigned copper, supported pad shapes, saved fills and stackup |
| [IPC-2581C](IPC.md) | IPC-2581 connectors and vias | Source layer names, dielectric settings, physical lands, drill spans and pins |
| [ODB++](ODB.md) | ODB++ copper import | Single step, positive planar features, EDA nets and manually supplied stack dimensions |
| [Allegro route CSV](ALLEGRO.md) | Allegro route bridge | Experimental exporter, selected signals, uniform geometry and explicitly assumed reference plane |

The local app accepts one request up to 32 MiB. Binary ODB++ archives use
base64 which adds roughly one third to the request size. For larger files
put inputs under `runs/` and edit project-relative paths in the JSON.
Use a fresh output directory per job. Avoid sharing sensitive model data,
job paths or reports.

## Explore

Zoom with the wheel, drag to pan and use **Fit** to reset. Choose one copper
layer for overlapping objects. Hover to read position, net and layer. Search
for a net or pin, then select it on the canvas or in the filtered list. The
list shows up to 200 matches. The display uses the solver's resolved copper
polygons. It omits component bodies, artwork and manufacturing details.
The inspector reports excluded objects from the board inventory.

The standalone HTML works offline. Select **Prepare study** to display a JSON
job. In the workbench the button instead loads an editable study in the left
panel. Check the job and press **Run study**. This always creates a new
result folder. Reopen the layout study to change selections.

## Pick signals and ports

* **Uniform pair.** Set the click assignment to Signal +, Signal − or Reference,
  then click a trace or choose a net in the corresponding drop-down. The route
  solver checks alignment and reference copper. Ports sit at trace ends.
* **Eight pairs.** Choose the reference net and order the eight pairs by
  physical position. The explorer proposes name matches such as TX1_P/TX1_N,
  DP+/DP− (ASCII minus), RXP0/RXN0 and DQS_P[1]/DQS_N[1]. It sorts names
  numerically. This does not verify connectivity, direction or coupling.
  Clear the list and check pairs in order, or choose the two nets and use
  **Add to lane list**. Eight detected pairs are preselected for review.
  The generated [OSFP job](OSFP.md) contains only the PCB. Add the actual
  connector file, pin mapping and baud rate. Inspect `ports.csv`.
* **DC.** Choose DC and set the click assignment to Source +. Select the
  supply and return pins at the source, then the load. The role advances
  after each selection. Supply and return must match across ends. Check
  voltage, load, plating and mesh settings. The DC path models a single
  source and load in this form. The JSON supports additional loads.
* **3D.** Choose one or eight pairs. Select **Draw 3D window**, then drag
  across the board. **Fit via bank** suggests a rectangle using drill centers
  on every selected signal. Check and adjust the window. The left and right
  boundaries are the near and far port planes. A unique adjacent reference
  is inferred separately at each end. For ambiguous returns specify
  `near_layers` and `far_layers` as [signal layer, return layer] in the JSON.
  Each end must have one continuous crossing per signal on a shared layer.
  Keep holes away from window edges. The solver checks port area and
  conductor connectivity. Arbitrary internal point feeds are unsupported.

## Repeatable examples

Run from the repository root after installing dependencies.

```powershell
python -m emlab ipc examples/ipc_vias.json -o runs/ipc_vias
python -m emlab board examples/ipc_vias_dc.json --fields -o runs/ipc_dc
python -m emlab odb examples/odb.json -o runs/odb
python -m emlab allegro examples/allegro.json -o runs/allegro
python -m emlab layout examples/layout.json -o runs/layout
python -m emlab osfp examples/bank3d.json -o runs/bank3d
python -m emlab osfp examples/bank_vias.json -o runs/bank_vias
```

The final example is a larger optional direct solve. It uses a synthetic
16-via transition between F.Cu and B.Cu through a shared reference-plane
opening. The IPC, ODB++ and Allegro importers write
`imported.kicad_pcb` for further inspection. All examples are synthetic.

## PDF reports

Install the optional renderer separately. Playwright uses its Chromium
installation or falls back to an installed Microsoft Edge. These commands
use the active project environment.

```powershell
python -m pip install -r requirements-pdf.txt
python -m playwright install chromium
python -m emlab osfp examples/osfp.json -o runs/eight-pdf --pdf
```

Alternatively check **Include PDF** in the workbench. Rendering runs
headlessly and blocks external page requests. Open `report.pdf` in the output
folder. The footer identifies the study, version and input hash prefix.
The PDF captures the default report state. For interactive probes and
alternative fields use the HTML. The OSFP PDF omits the raw matrix appendix,
which remains available in `summary.json`. The optional
`python -m tests.check_layout` exercises three import-to-study paths, DC
pin assignment, PDF download and a two-via full-wave window in a headless
browser after generating the demo library.

## Connectivity and physical quantities

Layout, IPC and ODB++ studies write connectivity.json. Each named net
lists projected copper area, foil volume where thickness is known, and
drawn segment and arc lengths by layer. Lengths exclude vertical travel.
Volumes exclude barrel plating. Separate islands are joined through
plated barrels on retained lands. Each group lists associated pins,
barrels and layers. The viewer summarizes the groups and lengths.

Review split_nets for disconnected pours or interrupted paths. Separate
islands can be intentional. Check unresolved pins and excluded artwork
before using the inventory. Group membership describes conductive geometry
on a single net, with no package or component internals. It does not model
electrical impedance, heat transfer, or current limits.
