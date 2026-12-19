# DEF special-net analysis

Run `python -m emlab defgrid examples/defgrid.json -o runs/defgrid`. This offline handoff uses a DEF export from an IC layout tool. The [synthetic design](../examples/defgrid.def) follows the special wiring syntax in the [LEF/DEF 5.8 Language Reference](https://studylib.net/doc/28074271/lefdef-5.8-language-reference), pages 311 onward.

Select one SPECIALNETS power rail on a single metal layer. Provide the process sheet resistance in ohms per square. Give source and sink locations in micrometers on stripe centerlines. The reader converts UNITS DISTANCE MICRONS coordinates, expands wildcard positions and splits Manhattan paths at contacts and same-layer centerline intersections. Each branch resistance equals sheet resistance times length divided by width.

Supported paths use ROUTED or FIXED, NEW branches, explicit positive widths and optional SHAPE STRIPE. Selected paths with vias, geometry extensions or overlapping collinear sections are unsupported. Nonselected nets, logical connections, physical pin shapes, finite-width overlap and ground impedance are excluded. Review supply and load pin mapping independently.

The model.cir output can be replayed by the circuit solver using the node names in summary.json. Inspect reported voltages and distribution loss. [Tests](../tests/test_defgrid.py) check current splitting at a crossing, internal contacts and SPICE replay. Live Innovus and Virtuoso sessions are outside scope.
