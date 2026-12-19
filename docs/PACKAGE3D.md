# Package parasitic back-annotation

Run the [synthetic wire and ball](../examples/package3d.json) from the project root.

```sh
python -m emlab package3d examples/package3d.json -o runs/package3d
```

Use a split schematic in the existing circuit device syntax. Each link bridges two distinct named non-ground nodes already in the deck. Omit ideal shorts across those nodes. The example includes a land capacitor between the wire and ball. Set `probe` and the logarithmic `ac` sweep as in the circuit solver. Optional edits replace fields of named links on a copy without changing kind or connectivity.

Wire, lead and bump paths use a round section along an XYZ polyline in mm. Balls use a spherical center, equatorial diameter and height between symmetric horizontal contact cuts. Set resistivity per element. All centerline points must clear a perfect ground plane at z = 0 by more than the conductor radius. Coordinates do not establish electrical connections. Check joint positions and clearances separately.

For screening, R integrates bulk DC resistivity over local axial slices. L, C and dielectric G use local round-wire-over-plane coefficients in one homogeneous medium integrated along the path, with each ball approximated by its equatorial diameter for those three terms. The solver inserts series RL and equal endpoint shunts for C and G. Inspect `model.cir` and `sweep.csv` or replay using the circuit solver with the same probe and AC settings.

This approximation is most applicable to electrically short horizontal paths. It neglects mutual coupling, internal inductance, skin effects, contact resistance, end fringing and discontinuities. Ball and vertical reactances are rough estimates. Use a field extraction for high-frequency package signoff. [Tests](../tests/test_package3d.py) check TEM propagation, axial ball resistance, DC voltage division and netlist replay.
