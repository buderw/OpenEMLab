# Moving radio links

Run the [synthetic dual-band example](../examples/rfscene.json) from the project root.

```sh
python -m emlab rfscene examples/rfscene.json -o runs/rfscene
```

Give increasing snapshot times in seconds. Each transmitter and receiver has a unique name, initial Cartesian position in meters and optional constant velocity in meters per second. Transmitters specify carrier frequency and radiated power. Antennas are isotropic by default. A positive cosine order n gives gain 2(n+1) times the positive part of the cosine to power n, measured from the normalized axis, default +z. The axis remains fixed as the antenna moves.

## Platform geometry

An opaque zero-thickness rectangle has opposite low and high corners equal in exactly one coordinate. Its scalar field reflection coefficient has magnitude between zero and one and phase in degrees. Set magnitude to zero for a fully absorbing obstruction. Antennas must stay off panels. Use nonoverlapping panels. Edges count as hits. A ray coplanar with a panel does not cross it.

For every snapshot and pair, the solver tests direct visibility, mirrors the transmitter across each panel and tests whether the image ray strikes that finite panel. Other panels can block either leg. Each surviving path contributes a complex amplitude proportional to the square root of the transmit gain, multiplied by the reflection coefficient and exp(-j 2 pi distance / wavelength), divided by distance. The channel additionally includes the square root of receiver gain and the wavelength divided by 4 pi. For a lone isotropic free-space path this gives the Friis power ratio after squaring the magnitude.

## Dataset and statistics

The synthetic dataset in `sweep.csv` contains Cartesian positions, frequency, geometric path count, first geometric delay in seconds, real and imaginary channel voltage ratio, received power and equivalent power density for each link and snapshot. A blocked link has a blank delay. Paths are counted before gain weighting. Receiver gain affects power received but does not change incident density.

Paths from a given transmitter add coherently. Different transmitters contribute independent powers. The report aggregates by receiver and snapshot. Mean and 95th percentile give equal weight to each receiver-time sample, including blocked samples. Check time spacing for phase aliasing and narrow obstructions. Repeat at finer sampling before interpreting peaks.

These are scalar far-field estimates with one specular bounce, constant reflection coefficients and frozen geometry per snapshot. Missing effects include diffraction, polarization, diffuse scattering, mutual coupling and motion during propagation. Equivalent density uses squared scalar field amplitude and does not resolve vector power flow, tissue absorption or spatial exposure averaging. The outputs cannot establish regulatory compliance.

[Regression tests](../tests/test_rfscene.py) compare free-space transfer, moving carrier phase, image reflection, obstruction and antenna orientation.
