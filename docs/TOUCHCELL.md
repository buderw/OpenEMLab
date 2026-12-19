# Touch strip unit cell

Run `python -m emlab touchcell examples/touchcell.json -o runs/touchcell` with the [synthetic layout](../examples/touchcell.json).

The cell spans width_mm horizontally with mirror symmetry on the sides. Long electrodes occupy disjoint [left,right] intervals in mm at the base and cover interface. Both layers use thickness_mm and real relative permittivity er. The base rests on a ground plane. The touched case adds an ideal grounded strip at finger_mm on the upper cover surface. The geometry is invariant along length_mm. Use long strips where end effects are negligible.

Inside, linear triangular electrostatic FEM supplies the Dirichlet energy. At the upper surface a nonlocal boundary integral represents the semi-infinite air strip. Its Dirichlet-to-Neumann kernel is a truncated cosine series. Each transverse cosine of order n decays vertically at rate n pi / width. Exact integrals against linear nodal traces give the dense boundary stiffness. The uniform mode carries zero exterior flux. This model is specific to a flat interface and vertical symmetry walls.

Solve one unit voltage per electrode with all other terminals grounded. In matrices.csv the diagonal of each Maxwell matrix is self capacitance and negative off-diagonals give pairwise coupling with reversed sign. Delta means touched minus bare. Finger coupling in summary.json uses the positive mutual convention. All capacitances are in pF. Refine pitch_mm, then increase modes independently of pitch. The default uses four modes per horizontal node.

The [checks](../tests/test_touchcell.py) cover parallel plates, a single exterior cosine, symmetry and reciprocity. Body impedance, finite strip ends and controller electronics are excluded.
