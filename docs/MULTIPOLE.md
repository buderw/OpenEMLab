# Multipole capacitance

Run `python -m emlab multipole examples/multipole.json -o runs/multipole` for two synthetic arrays. Each group lists 3D sphere centers in mm and one radius_mm. An ideal connection fixes the same potential on all spheres in the group. Specify the surrounding relative permittivity er. Each center separation must exceed twice the largest radius.

A collocation model places one monopole at each center, using the isolated-sphere self potential and free-space interactions in a homogeneous dielectric. A GMRES solve sets each group to one volt in turn. Sum its charges by group to obtain Maxwell capacitance in pF. The model omits induced higher moments on individual spheres. Use well-separated spheres.

Depth sets octree levels below the root. Occupied boxes accumulate charge and dipole moments upward. Sufficiently separated pairs translate those moments to local potential and gradient. These local expansions propagate down the octree and unresolved neighbors contribute directly. The opening parameter bounds box diagonal divided by pair separation. Decrease it to tighten the far approximation. Depth controls leaf occupancy and memory use. For small arrays, direct dense methods can be faster.

The reported maximum direct residual evaluates all monopole interactions in chunks after the iterative solves. This independent check costs quadratic work and measures only multipole truncation and linear solve error. It cannot establish the accuracy of the sphere model itself. [Tests](../tests/test_multipole.py) check an isolated sphere, reciprocity, convergence and direct interaction error.
