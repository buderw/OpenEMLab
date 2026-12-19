# Parallel harness screening

Run `python -m emlab cable examples/cable.json -o runs/cable`. The synthetic example drives one conductor and measures two neighboring conductors on a uniform straight run. Use a dedicated job directory for design data.

Define one to sixteen nonintersecting circular wires in a homogeneous dielectric above an infinite conducting ground plane at y = 0. Coordinates and radii are millimetres. Length is in metres. Assign each wire a unique name and two distinct connector pin labels. The conductors run from near pins to far pins without branches or splices. All source and load impedances are positive real resistances to ground. The drive is a single near pin selected by wire name. Non-driven sources terminate in their source resistances.

## Extraction

The electrostatic boundary solver partitions each conductor circumference into constant-charge circular panels. A mirrored charge of opposite sign enforces the ground potential. The potential kernel is the logarithm of the ratio of image distance to real distance, integrated over each panel. The solver removes the diagonal logarithmic singularity analytically. Midpoint potentials impose unit excitation on one wire at a time. Integrating conductor charge yields Maxwell capacitance per metre. The report shows reciprocity error before symmetrization and a separate voltage residual at panel ends. Repeat with more panels to check convergence, especially for close spacing. The total mesh limit is 640 panels.

For homogeneous TEM propagation, velocity v equals the speed of light in vacuum divided by the square root of relative permittivity. The inductance matrix is inverse capacitance divided by v squared. The characteristic impedance matrix is inverse capacitance divided by v. Each line end uses its own real power-wave reference. The solver computes scattering from the coupled voltage and current transfer matrix at each supplied frequency, including reflections from unmatched terminations.

## Results and limits

`summary.json` includes matrices in wire order, near pins followed by far pins in port order, and sampled peak NEXT and FEXT in signed dB relative to the incident power wave. Driven insertion and return losses use positive loss in dB. `sweep.csv` contains real and imaginary parts of the driven scattering column, with one-based port indices. Refine the sweep around extrema. The report plots values down to -300 dB.

Use this model for coupling trends among parallel unshielded wires above a common reference. It omits twist, insulation interfaces, conductor loss, radiation, bends, discontinuities, connector fields and nonideal ground impedance. Pin labels preserve endpoint mapping only. Validate geometry and loss assumptions before comparison with a measured harness.
