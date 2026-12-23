# Local tetrahedral refinement with Gmsh

The optional `volume_mesher: "gmsh"` setting creates an unstructured
tetrahedral volume for sheet copper. Install the optional Python package
in the same environment as OpenEMLab. Gmsh may require system graphics
libraries even when run headlessly. The solver never opens the Gmsh UI.

```powershell
python -m pip install gmsh==4.15.2
python -m emlab cutout examples/local_via.json -o runs/local_via
```

Open [the example](../examples/local_via.json) to change the mesh.
`mesh_mm` sets the far-field size. Each `refine` box has XY
`bounds_mm`, a smaller `pitch_mm` and optional `z_mm` limits. Positive
depth runs from the first retained copper layer toward the bottom of
the board. Negative depth is in the upper air region. Omit `z_mm` to
refine across the stack. Sizes are meshing targets. A small box between
mesh vertices may have little effect. Inspect the actual VTU and rerun at
a smaller pitch before drawing conclusions.

The mesher fragments dielectric slabs, copper sheets, polygonal bore
volumes and port edges together. Each ply subdivision adds an interface,
so start with one cell per ply. Checks cover volume per slab, internal
cracks, copper area, barrel wall area and port coverage. Mesh counts and
the chosen mesher appear in the summary. The existing tetrahedron and
free-edge limits still apply. Tiny geometry can make the unstructured
mesh more expensive than the default extruded mesh.

Single and double backdrills use local counterbore prisms. Each residual
stub ends at its own depth without splitting the entire dielectric slab.
Check convergence along the signal path as well as near the drill.
Use the default `extruded` mesher for finite foil and
`edge_refinement_mm`. Gmsh sessions are serialized within a process.
Run the solve separately from any existing Gmsh session.

## Checking the straight control

Run `python -m benchmarks.ports --gmsh` to compare the extruded controls
and three Gmsh configurations with a separate 2D solution. Inspect
`runs/port_benchmark/report.html` and its companion summary. In this
synthetic study a fine mesh near the terminals alone increased reflection
error. The interior still had coarse cells around the traces. Refine
along both traces and around discontinuities, then compare complex
transmission and reflection on successive meshes. The examples exercise
sensitivity and do not demonstrate mesh independence.

## Inspecting tetrahedra

Both meshers include `mean_ratio` in the VTU cell data. A regular
tetrahedron scores one. Flat or stretched cells approach zero. The ratio
is 12(3V)^(2/3) divided by the sum of the six squared edge lengths.
`mesh.mean_ratio` lists the minimum, fifth percentile and median over
field cells, plus the worst cell's zero-based index and center in mm.
Examine the location before adjusting the pitch or ply subdivision.
Shape alone cannot establish field convergence.
