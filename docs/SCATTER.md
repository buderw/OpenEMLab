# Physical optics and thin-wire scattering

Run the [synthetic plate and wire](../examples/scatter.json) with

```sh
python -m emlab scatter examples/scatter.json -o runs/scatter
```

A unit peak plane wave travels along +x with electric field polarized along z in free space. Azimuth runs from +x toward +y in the equatorial plane, so 180 degrees gives backscatter. The convention is positive j omega t. The CSV contains total bistatic radar cross section and the z component of scattered field multiplied by range with outgoing propagation phase removed.

Give each PEC rectangle a center and two perpendicular full edge vectors in meters. The physical optics model doubles the incident tangential magnetic field equivalent current on the illuminated face. Analytical integration produces a pair of sinc aperture factors. Use electrically large faces away from grazing incidence. Shadowing, edge diffraction and repeated reflections are excluded.

An optional straight PEC wire parallel to z uses a Galerkin electric field integral equation. Piecewise linear axial currents vanish at both tips. The reactive Green function uses radius-softened distance. The radiation term uses the exact axial line kernel. Use 6 to 32 segments of length between 2 and 20 radii, at most 0.8 radians of electrical length per segment and electrical radius at most 0.1 radians. Compare solutions at multiple segment counts.

The report lists a projected characteristic-mode decomposition of the wire, retaining radiation eigenvalues above 1e-8 times the largest. The generalized reactance eigenvectors are normalized to unit radiation quadratic form. Each real shape has a complex drive weight and a significance equal to the inverse magnitude of 1 + j times its eigenvalue. Signs of shapes and weights can reverse together. Inspect modal relative error against the full driven solution. These diagnostics omit weakly radiating subspaces and do not estimate quality factors. The total scattered field uses the full wire current.

The two representations share illumination and add coherently in the far field. They omit mutual rescattering. Use separated, unobstructed objects. The [tests](../tests/test_scatter.py) check a plate null and broadside peak, phase cancellation, current refinement, modal reconstruction and independent solid-angle integration of radiated power.
