# Rigid-flex bending

Run the [synthetic three-region strip](../examples/flex.json) from the project root.

```sh
python -m emlab flex examples/flex.json -o runs/flex
```

List straight contiguous strip regions from the clamped origin toward the free end. Assign a length, width and number of uniform segments per region, with layers listed from bottom to top. The neutral plane is weighted by modulus and thickness. Each layer contributes its own bending rigidity plus the parallel-axis contribution about that plane. Use effective properties for patterned copper. Each strain limit is a user-defined positive percentage.

The undeformed centerline extends in positive x. The tip force components remain in fixed XY directions in newtons and positive tip moment rotates counterclockwise in N mm. The discrete elastica minimizes bending energy minus load work with each segment oriented at its midpoint rotation. The solver follows a stable branch by stepping up the load and checking the tangent stiffness. It rejects unstable states and under-resolved rotations. It does not track post-buckling branches.

Review the region table for signed layer bending strains, worst absolute strain and margin in percentage points. Curvatures use segment midpoints, so refine near the clamp and region changes. The exported `sweep.csv` maps material arc length to deformed neutral-axis coordinates and section angles.

This model assumes an inextensible planar strip with perfectly bonded layers and small material strains even at large rotations. Neutral axes meet at region boundaries. There is no torsion, self-contact, membrane stress, junction concentration or fatigue model. The [tests](../tests/test_flex.py) check a circular arc under a tip couple, piecewise rigidity, small-load compliance, refinement and buckling rejection.
