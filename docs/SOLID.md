# 3D copper DC conduction

Use this worker for through-thickness current, spreading from a finite pad and vertical current flow through plated barrels. It solves electric potential in the actual conductor volumes. The insulating surroundings have zero normal current. The electromagnetic wave and differential-pair analyses are separate studies.

```powershell
.venv\Scripts\python.exe -m emlab solid examples/solid_vias.json -o runs/solid
.venv\Scripts\python.exe -m pytest tests/test_solid.py -q
```

The CLI writes a summary, a VTU volume mesh, a manifest and an offline surface viewer. It does not launch a browser. To inspect the solution later, open **report.html**, select voltage or current density, then choose a layer or barrel. Thickness exaggeration is visual only. The surface plot shows averages at exterior triangles. Use **solid.vtu** in a VTK-compatible viewer for sections through the interior.

## Geometry and contacts

For a geometry-only import, use `python -m emlab solid examples/all_copper.json -o runs/copper`. Set mesh_only to true and omit the supply and loads. The default in this mode is all named copper nets. No voltage or current is fabricated for this mesh. A DC solve normally selects the terminal nets. Set all_nets to true in a DC study to include unrelated copper too.

Check inventory in summary.json. It records feature counts by net, meshed nets, excluded nets and detected unassigned features or visible copper graphics. The inventory is a check on supported source objects. It cannot prove that every KiCad drawing or fabrication feature is represented. Unsupported selected pad stacks and plated slots stop the solve. Graphical copper, unassigned metal and Edge.Cuts milling are outside this importer. Curved trace centerlines use chord segments with sagitta controlled by arc_tolerance_mm, default 0.001 mm, capped at 5% of width. Round pads and drills are polygonal.

The viewer projects the boundary triangles of each region. It uses depth sorting, so near-coincident faces can obscure one another. Isolate a region to inspect a barrel. The volume file retains interior tetrahedra. Its coordinates use millimetres. Meshing covers macroscopic metal geometry. The microscopic foil profile is handled by loss models in the RF studies.

The [example](../examples/solid_vias.json) uses the same pad names, source and fixed-current sinks as the [KiCad board worker](BOARD.md). Both power and return conductors are meshed. The same importer limitations apply to copper features and drill shapes. The 3D worker keeps disconnected copper islands, flags them and masks them from the solution. It does not model package leads, solder joints, dielectric current or matching electromagnetic ports.

| Input | Meaning |
|---|---|
| board | KiCad PCB path, resolved from the process working directory |
| mesh_mm | Cartesian XY subdivision pitch before polygon triangulation, default 0.5 mm |
| thickness_cells | Positive integer number of subdivisions across each copper foil, default 1 |
| barrel_cells | Positive integer number of axial subdivisions in each dielectric gap, default at least two with approximately 0.2 mm maximum step |
| plating_mm | Radial wall thickness added outside the finished bore. Required when selected nets have plated holes |
| contact_mode | **face** ties the outer pad surface on the footprint side. **through** ties all nodes inside that pad footprint across its copper foil |
| contact_ohm | Optional external series resistance keyed by pad name |
| rho_ohm_m | Uniform fixed-temperature copper resistivity, default 1.724 × 10⁻⁸ Ω·m |
| thickness_mm_by_layer | Optional layer thickness overrides |
| z_mm_by_layer | Explicit copper midplane depths, increasing top to bottom, if stackup is unavailable |

A through-hole pad contacted in face mode uses the exposed annulus on the footprint side. The barrel wall and remaining copper solve freely. Through mode is useful for comparison with ideal sheet contacts. It does not make the entire barrel equipotential. The solver accepts one voltage source and positive fixed-current loads. All active terminals must connect to the corresponding source polarity through copper. Extra series contact drops appear in external terminal readings.

## Mesh and equations

1. Build a planar subdivision from all selected copper, pad, bore and plated annulus boundaries together with the XY grid. Triangulate the resulting faces once for every physical layer.
2. Extrude selected triangles between top and bottom foil faces. Extrude the barrel annulus between adjacent foil faces across each dielectric gap. Copper in the foil thickness already includes the landing annulus.
3. Split each triangular prism into three tetrahedra. A global planar node order fixes the diagonal on every shared wall. Copper and barrel elements share interface nodes. Every tetrahedron is reoriented to have positive volume.
4. Assemble a linear scalar potential FEM system. Each element contributes its volume divided by resistivity times the inner products of the four basis gradients. Merge equipotential contact nodes, stamp external contact resistances and solve the reduced sparse system.
5. Recover J = −∇V/ρ and element dissipation ρ|J|² times element volume. Barrel current is the integral of the axial current density over the gap volume divided by the gap depth. Positive means downward. Gaps on multilayer barrels are reported individually.

**summary.json** lists conductor counts, enclosed holes, declared drills and copper areas by layer. A drill outside copper does not create an enclosed hole. Open cutouts can also intersect exterior edges. The mesh audit compares each tetrahedral region volume against its polygon area times depth. A second check counts exposed faces and compares their area against the analytical sum of the polygon extrusions after subtracting hidden landing interfaces. Relative errors over 1e-4 reject a mesh. These checks use the faceted geometry. For comparison each barrel record also supplies the circular annulus area. The 64-sided bore and outer cylinder introduce roughly 0.16% area error in the example, independent of solver residuals.

**solid.vtu** uses coordinates in mm. X and Y follow KiCad, and +Z goes downward. Potentials are in volts. Field vectors retain SI units.

| Association | Arrays |
|---|---|
| Points | voltage_V, terminal_id, active |
| Tetrahedra | J_A_per_m2, loss_W, region_id, active |

A zero terminal ID indicates ordinary copper. Other IDs correspond to **mesh.terminal_ids**. Region IDs correspond to **mesh.regions**. Mask out inactive elements and points before computing statistics. Their stored zero values are placeholders for unknown potentials.

## Validation

The through-contact two-strip board agrees with the analytical 0.753714286 V loop reference to within 1 part per million at three pitches. A separate uniform annulus pair test checks axial resistance against both the exact cylinder and the polygonal mesh. The mesh export test checks positive element orientation, clear bore and slot centers, terminal voltages, signed barrel current and integrated loss.

The example via coupon has a 1 V source, 5 A load, two plated vias, one slot and an unpowered island. The following values were obtained with face contacts.

| XY pitch (mm) | Foil cells | Gap cells | Tetrahedra | Load (V) | Copper loss (W) |
|---:|---:|---:|---:|---:|---:|
| 1.00 | 1 | 8 | 14,232 | 0.743336 | 1.28332 |
| 0.50 | 1 | 8 | 23,412 | 0.743149 | 1.28425 |
| 0.25 | 1 | 8 | 57,468 | 0.742801 | 1.28600 |
| 0.25 | 2 | 16 | 114,936 | 0.742777 | 1.28611 |

This sweep measures discretization sensitivity on one coupon. The example uses a single foil cell for speed. Refine both in-plane and depth directions for your geometry. Thin, stretched tetrahedra can be poorly conditioned, and pointwise current peaks at corners depend strongly on mesh and contact shape. Relative KCL and power errors above 1e-6 trigger a warning. They check numerical balance separately from geometry accuracy. The current desktop implementation limits the grid to 250,000 XY cells, 100,000 unique 3D nodes and 400,000 tetrahedra. Start with a small cutout.
