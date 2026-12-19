# Stepped-impedance microstrip low-pass synthesis

Run the [synthetic stepped line](../examples/planarfilter.json) with

```sh
python -m emlab planarfilter examples/planarfilter.json -o runs/planarfilter
```

Choose an order from 2 to 11. Supply equal source and load reference impedance, a higher series-line impedance and a lower shunt-equivalent line impedance. Specify the substrate height between copper surfaces, relative permittivity, foil thickness and allowable trace width range. Both target widths must be attainable within that range.

The synthesis starts with a Butterworth ladder. Each series inductor maps to a short high-impedance section of electrical length g times reference impedance divided by high impedance. Each capacitor maps to a low-impedance section of length g times low impedance divided by reference impedance. Here g is the normalized prototype coefficient. These approximations set relative phases. The solver cascades lossless transmission-line ABCD matrices and rescales all lengths together to place the first detected half-power crossing at the requested cutoff. If a section needs at least a quarter wavelength, increase impedance contrast.

Width inversion uses scikit-rf's quasi-static Hammerstad-Jensen model including copper thickness. Each effective permittivity sets the physical length for its assigned phase. The response includes electrical length but excludes dispersion, loss, coupling between steps, transverse modes and step discontinuity parasitics. Compare against a full-wave extraction before fabrication, especially for wide short sections.

## Outputs

* `filter.s2p` contains complex scattering parameters from DC through four times cutoff, referenced directly at the two ends of the stepped copper. Verify the high-frequency spurious passbands independently.
* `filter.kicad_pcb` contains top RF copper and a bottom reference plane as filled polygons. The coupon has no components, pads or launches. Inspect unconnected island retention settings before refilling zones in KiCad. The automated checks use OpenEMLab's PCB importer. Native KiCad processing remains unverified.
* `summary.json` lists section impedances, widths, lengths, phase and effective permittivity, along with lossless power closure.

[Tests](../tests/test_planarfilter.py) verify a uniform matched line, even and odd filters, half-power cutoff, full two-port unitarity and reimported copper area.
