# Periodic dielectric cells

Run the [synthetic dielectric grating](../examples/wavecell.json) from the project root.

```sh
python -m emlab wavecell examples/wavecell.json -o runs/wavecell
```

The solver models an infinitely repeating cross section in x, invariant in y. A unit plane wave in air illuminates the stack from below along positive z. The electric field points along y (TE). Positive angles tilt toward positive x. The time convention is exp(-j omega t).

* Set the square grid pitch with `step_mm`. The period is `columns` times that pitch.
* List `layers` from bottom to top. Each has a thickness of `rows` grid steps and a real relative permittivity `er`. Optional `tan_delta` adds dielectric loss. An optional zero-based range from `first` inclusive to `stop` exclusive fills only those columns, leaving air elsewhere in that layer. Omit both to fill the width.
* Specify `air_rows` of vacuum and `pml_rows` of absorbing mesh on **each** side in z. Use at least two air rows and six PML rows. Start near 24 PML rows and compare against thicker absorbers.
* Set `angle_deg` between -75 and 75 degrees and supply 2 to 101 increasing values in `frequency_hz`. The solver requires at least eight cells per shortest material wavelength and supports up to 24,000 nodes.

## Interpreting the sweep

The scattered-field Helmholtz equation uses centered finite differences. The lateral faces are linked by the Bloch multiplier exp(j kx period), with kx fixed by incidence in air. A quadratic imaginary coordinate stretch absorbs outgoing scattered fields before the exterior zero-field boundary. The incident field uses the vacuum grid dispersion relation so empty air produces zero scattering.

In `sweep.csv`, r and t are complex specular field amplitudes with both phases referenced to the lower stack face. An empty cell gives t = 1. R and T include every propagating discrete Fourier order weighted by longitudinal grid flux. Absorption integrates the material loss density independently. The signed balance error is one minus R, T and absorption. Values are power fractions. Numerical residuals are left visible.

Check convergence by halving the pitch and doubling all grid counts and column indices to preserve dimensions. Independently increase air and PML depth. Grazing orders and diffraction thresholds can lead to poor absorption in a finite PML. Small power imbalance alone cannot establish phase accuracy. The [tests](../tests/test_wavecell.py) include an analytic slab at normal and oblique incidence, translation of a lossy grating, a multi-order case and a PML depth comparison.

This study assumes nonmagnetic isotropic dielectrics with rectangular sections. The scalar boundary operators apply only to this solver. No finite array edges, cross-polarization or 3D PCB cutout boundaries are modeled.
