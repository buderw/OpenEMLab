# Prismatic package analysis

Run the [synthetic die, spreader and via](../examples/prism.json) with

```sh
python -m emlab prism examples/prism.json -o runs/prism
```

The model solves vertical DC conduction between equipotential bottom and top faces. The bottom is grounded and fixed at base_C. All other faces are thermally insulated. The imposed current_A scales the unit-voltage solution. Set it to zero for thermal-only analysis if no path spans the stack. Joule heating transfers to the thermal solve as a uniform source per element. All interfaces bond perfectly, with constant material properties.

Define the rectangular size_mm and list layers bottom to top. Set thickness_mm and the number of vertical slices per layer. Provide positive thermal conductivity k_W_mK, nonnegative electrical conductivity sigma_S_m and optional total power_W. A rectangular patch replaces its parent material through that layer. Give it its own conductivities and optional total power. The parent power applies to the remaining volume only. For example, a narrow powered region can screen die hot spots and a conducting patch through insulation represents a solid rectangular via. This model excludes transistor physics, air bridges over voids, frequency-dependent effects and circular plated holes.

Patch bounds are [x0,y0,x1,y1] in mm. Overlap within a layer is unsupported. The global pitch_mm sets an in-plane spacing target. A smaller patch pitch refines the whole column of material across the interface. The solver divides the footprint at all patch edges and triangulates each tile independently in normalized local coordinates. Neighbors agree on the finer shared edge subdivision. Layers use the same interface triangles, extruded independently and joined by exact node coordinates. This conforming merge assumes matching faces. The solver integrates six-node triangular prism stiffness exactly. Increase resolution near contacts and compare resistance and peak temperature. Limits are 32000 wedges and 16000 nodes.

The volume file prism.vtu contains node fields and element powers. Layer indices and region indices start at zero, counting the layer material first and then each of its patches in input order. The surface.vtu file contains boundary triangles and quadrilaterals with the same node fields. All coordinates are in mm. Voltage applies only at nodes marked active on spanning conductor paths. Use the [regression tests](../tests/test_prism.py) for the analytic two-layer slab, isolated via, linear field and boundary conformity checks.
