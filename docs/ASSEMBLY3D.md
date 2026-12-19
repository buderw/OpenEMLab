# Populated assembly heat

Run the [synthetic example](../examples/assembly3d.json) from the project root.

```sh
python -m emlab assembly3d examples/assembly3d.json -o runs/assembly3d
```

Supply a KiCad board with a rectangular Edge.Cuts outline and general thickness. Coordinates are in mm with the bottom face at z = 0. Select components by footprint reference. For an orthogonal top or bottom component, set local `size_mm` (three positive lengths centered in XY at the footprint origin) or provide `height_mm` with one side-specific Fab rectangle in the footprint. Unselected footprints are reported. Define extra mechanical solids using global lower-corner `origin_mm` and positive `size_mm`. Use `edits` to translate or resize bodies about their minimum global corner after placement. The source board remains unchanged.

Every body including the substrate needs isotropic conductivity `k_W_mK`. Optional `power_W` is distributed uniformly by volume. Positive overlap fails with the offending names and overlap volume. Contact by only an edge or point is unsupported. Coincident face patches bond perfectly. Disconnected parts exchange heat only with the prescribed ambient.

Each solid may override the default `pitch_mm`. The finest applicable interval wins along each axis. Grid planes propagate across other solids for matching faces. Each brick splits into six linear tetrahedra with a 60000-element study limit. The steady conduction solve uses lumped convection on all exposed faces at uniform `film_W_m2K` and `ambient_C`. Inspect nodal temperatures and numeric part IDs in `assembly.vtu` with the ID map in `summary.json`. Check convergence with finer pitches and compare heat balance.

This box model omits detailed copper, drills, solder joints, interface resistance, curved geometry, radiation and explicit air flow. The [tests](../tests/test_assembly3d.py) check the isothermal limit, external area, assembly edits, imported rotations, volume and element orientation.
