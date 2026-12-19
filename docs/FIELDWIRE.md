# Wire susceptibility and radiation

Run `python -m emlab fieldwire examples/fieldwire.json -o runs/fieldwire`. The synthetic study performs two independent sweeps over the same straight harness. One measures terminal pickup from a plane wave. The other predicts radiation from a near-end voltage source. Use consistent RMS phasors with the exp(+jwt) convention.

## Set up the harness and direction

Use one to eight round parallel wires in air above a perfect ground plane. The [cable](CABLE.md) section coordinates `x_mm` and `height_mm` map to global y and z respectively. The wires run along +x from zero to `length_m`. The ground is z = 0. Each wire has positive real source and load resistances to ground. Choose ascending positive `frequency_hz` samples and refine near peaks. The optional `panels` parameter sets the circumferential mesh count per wire.

The direction n points from the origin toward both the observer and the incident source. Azimuth rotates from +x toward +y. Elevation rises from the ground to 90 degrees at zenith. For a wave propagating along -n, polarization zero means the horizontal unit vector pointing toward increasing azimuth. Positive polarization rotates toward the direction of increasing elevation. All angles use degrees. At zenith choose azimuth -90 and polarization zero for an x-polarized incident field.

- `incident_V_m` is the incident wave amplitude before ground reflection, referenced to the origin. All independent circuit sources are off. `margin_V` is `pickup_limit_V` minus the largest terminal magnitude across the sweep.
- `drive_V` is the open-circuit voltage in series with the near resistance on wire `drive`. The observer is at `distance_m` along n. There is no incident wave during this calculation.
- `sweep.csv` gives complex terminal voltages to ground and emitted Cartesian fields. The report shows total field magnitude and the projection along the selected polarization.

## Computation and checks

The cable boundary solver supplies the capacitance matrix C. Air TEM propagation gives Z = inverse(C)/c. For each frequency the solver drives each terminal with a unit Thevenin source in turn, solving for forward and reverse waves with all resistances connected. It integrates each current against exp(jk n dot r) along the run and the two vertical pins. Horizontal image currents reverse and vertical images add. The resulting current moments M are normalized per source volt.

By reciprocity the pickup voltage at terminal p is -R_p times the dot product of incident E and M_p. For transmission, project the selected source moment transverse to n and multiply by -jk eta exp(-jkr)/(4 pi r) and the drive voltage. The matched-line test checks magnitude and phase at zenith. Horizontal polarization has a ground-reflection null at grazing incidence. Changing the termination environment can affect all wires.

## Limits

This is linear screening. The TEM currents omit radiation loading and scattering feedback. Use thin wires, electrically small cross sections and short vertical pins. Check panel convergence and repeat for multiple directions. A range warning flags distances below the largest of one longest wavelength, five harness diameters or twice the squared diameter divided by the shortest wavelength. Fields there are far-zone extrapolations. The model excludes near-field exposure, finite ground edges, dielectric boards, shielding, nonlinear protection, enclosure resonances and damage. A positive sampled margin cannot establish immunity or emissions compliance.
