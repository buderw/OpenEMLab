# Board vibration, support shock and drop screening

Run `python -m emlab vibration examples/vibration.json -o runs/vibration` from the project root. Review the acceleration, bending displacement and surface stress plots in `report.html`. The summary includes modal frequencies, per-component inertial loads, stress at the package center and corners, and violations of supplied acceleration and stress limits. The example uses synthetic package records and intentionally exceeds two acceleration limits.

## Mechanical assumptions

Use a rectangular board simply supported continuously on all four edges. Enter isotropic effective modulus in GPa, density in kg/m³, Poisson ratio, width, height and thickness in mm. Positions are measured from one board corner along the two plate axes. The study assumes small deflections and thin-plate bending without transverse shear or membrane loads.

The displacement basis is sin(mπx/a) sin(nπy/b). The two `orders` entries select how many harmonics to retain along each axis. Package records define a rectangular footprint, mass in grams and optional `limit_g`. Multiple components can reference the same package key. Each component adds mass at the mean translation over its footprint. The solver assembles the resulting coupled mass matrix and distributed support forcing, then solves a symmetric generalized eigenproblem. All modes share `damping_ratio`. Increasing the basis size checks modal truncation sensitivity. Check convergence especially for acceleration and stress.

## Excitation and assessment

* `sweep` uses peak sinusoidal acceleration perpendicular to the supports. The logarithmic grid includes every computed mode in the selected band. The solver finds the maximum von Mises stress over harmonic phase at each sampled position. A finer grid can reveal peaks between modes.
* `shock` uses a half-sine support acceleration of specified duration, followed by free ringdown. Supply either `peak_g` or free-drop `height_m` with an optional restitution coefficient from zero to one. The velocity change for a drop is (1 + restitution) times the free-fall impact speed. Peak acceleration is π times that change divided by twice the pulse duration. The solver evaluates the damped modal convolution and samples at least 40 points per fastest retained cycle and 100 per pulse.
* Acceleration includes the base motion. Displacement is relative to the moving supports. Component force is mass times peak absolute acceleration. Use `probes_mm` to add named board stress locations. The stress envelope is limited to these locations, the center and the package probes.

The drop pulse assumes rigid transfer of the specified impact waveform into all board supports. Actual packaging, contact duration and mounting compliance can dominate measured acceleration. Package stiffness, solder joint stress, damage, fatigue and nonlinear impact physics are outside the model. Limits are user-supplied screening values.
