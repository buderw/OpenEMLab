# One-dimensional pulsed plane waves

Run `python -m emlab fdtd examples/fdtd.json -o runs/fdtd`. The [example](../examples/fdtd.json) sends a Gaussian pulse at normal incidence through two resistive coatings, a relaxing dielectric and a spacer. The minimum shielding effectiveness across the sampled band is approximately 13.112 dB. The materials are synthetic.

## Define the stack

Enter layers in illumination order. Every layer spans the infinite transverse plane. Choose either a bulk layer or a zero-thickness sheet.

* Bulk layers use `thickness_mm`, `er`, `mr` and `sigma_S_m`. Relative permittivity and permeability default to unity and must be at least one. Conductivity defaults to zero. Use a whole number of cells per layer.
* The optional `debye` object has positive `delta_er` and `tau_ps`. With exp(+j omega t), relative permittivity is er + delta_er / (1 + j omega tau). Here er is the high-frequency limit. Static relative permittivity is er + delta_er. The polarization update uses trapezoidal integration and keeps separate pole states on both sides of each electric-field sample.
* Sheets use only `sheet_ohm` and an optional `name`. The frequency-independent sheet resistance is in ohms per square. Surface current density is tangential E divided by sheet resistance. This is a reduced model for thin resistive films. It omits skin effect and sheet reactance.

Set `dx_mm` for the whole grid. The time step is dx/c. Air padding is automatic with 24 cells on each side by default. Adjust `air_cells` from 4 to 512 to check the vacuum propagation paths. The solver requires 20 cells per shortest estimated bulk wavelength at `stop_hz`. It warns about inadequate skin-depth or relaxation sampling. Resolve these lengths and time scales separately when refining. Increasing resolution can exceed the 8192-cell, 120000-step or 60-million-update limits.

## Fields and spectral analysis

The solver advances transverse E and H on a staggered Yee grid. Electric nodes average adjacent half-cell properties. H occupies cell centers. In one dimension at the vacuum Courant limit, an outgoing vacuum sample moves exactly one cell in one time step. Each exterior copies that sample to absorb outgoing waves. The left boundary adds the incident field with the returning incident contribution subtracted. This condition is specific to normal incidence and vacuum exterior cells.

The incident Gaussian has peak `amplitude_V_m` (default 1), standard deviation 0.28 / stop_hz seconds and center at seven standard deviations. The initial sample is set to zero. The analysis subtracts the delayed incident field at the front face to isolate reflection. Both reflected and back-face transmitted spectra are divided by the front-face incident spectrum. Transmission includes the phase through the stack. Both reference regions are vacuum.

* `sweep.csv` includes complex electric-field reflection r and transmission t, shielding effectiveness -20 log10 |t| in dB and absorbed power fraction 1 - |r|^2 - |t|^2. The display floor on |t| is 1e-15. This is not a guaranteed measurement range.
* `transient.csv` records incident, reflected and transmitted electric fields in V/m versus time in seconds.
* `fields.csv` records E at time t and coordinate x in mm relative to the front face. H is sampled at t + dt/2 and x + dx/2. The final boundary has no H sample.
* The report contains an electric-field playback control and manual slider. Gold lines mark layer interfaces. Use `frames` from 2 to 300, capped at 500000 stored spatial samples. Frame thinning never affects the spectra.

The spectrum uses the actual FFT bins between `start_hz` and `stop_hz`. The spacing is approximately 1 / record duration. Increase `duration_ns` until echoes and polarization decay sufficiently. A warning is issued when the peak residual E over the last 5% of the record exceeds 0.01% of the maximum E. Check convergence against both duration and grid spacing before interpreting deep shielding or narrow resonances.

## Numerical checks

[Tests](../tests/test_fdtd.py) compare complex coefficients against independent continuum characteristic matrices. In vacuum the propagation delay is exact to numerical precision. A sheet at half the vacuum wave impedance reflects 25%, transmits 25% and absorbs 50% of incident power. The maximum absolute complex error over the example band changes as follows.

| Stack | 0.4 mm | 0.2 mm |
|---|---:|---:|
| 8 mm dielectric with er = 4 | 0.003170 | 0.000792 |
| 6 mm conductive magnetic slab | 0.001849 | 0.000462 |
| Two coatings and dispersive substrate | 0.000538 | 0.000134 |

This model excludes apertures, finite enclosures, oblique incidence, polarization conversion, PCB traces and cables. No measured shielding or enclosure correlation has been performed.
