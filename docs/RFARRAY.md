# Finite arrays and interference screening

Run `python -m emlab rfarray examples/rfarray.json -o runs/rfarray` from the repository root. The example uses a synthetic element pattern, a rectangular array with quantized steering, one receiver, a single obstruction and a nearby interferer.

## Array and pattern

Use `frequency_Hz`, total accepted `tx_dBm` and a radiation `efficiency` in (0,1]. All angles are degrees. Polar theta runs from +z to -z. Azimuth phi increases from +x toward +y. Use `steer` to set both angles.

* Set `layout.count` to [nx,ny] and `layout.pitch_mm` to [dx,dy] for a rectangular xy grid. Element numbering advances x first. Alternatively give `layout.positions_mm` as a list of distinct [x,y,z] centers. Coordinates are recentered at the centroid. Up to 256 elements are supported.
* Optional `amplitude` and `phase_offset_deg` are one value per element. Use nonnegative linear amplitudes. The array field sums each complex weight times exp(+jk r dot u). Steering applies phase -k r dot u_target before adding phase offsets. `phase_bits` rounds the result to hardware states. Zero selects continuous phases.
* Omit `element` for isotropic radiation. Otherwise set `element.file` to a CSV with headings `theta_deg,phi_deg,power_dB`. The file must include both poles, interior theta samples and every combination of theta and phi. A single phi represents axial symmetry. Multiple phi values wrap at 360 degrees. Pole samples and duplicate azimuths must agree. Interpolation is bilinear in linear power.
* Identical scalar elements share one orientation. Mutual coupling, vector polarization and platform scattering are excluded. The sphere integral uses solid-angle bands. Efficiency controls the absolute gain after normalization, so imported absolute gain offsets cancel. Compare several values of `step_deg` to assess angular resolution.

The report shows signed polar cuts and the azimuth sweep through the steering direction. The peak uses sampled directions. `pattern.csv` stores the full sphere in the input format with power expressed as gain in dBi. The logarithmic display floor is -300 dB. To reuse an exported pattern without changing its absolute normalization, use the same angular step and efficiency.

## Receiver budget

Each `links` entry gives the path direction from the transmit array, distance, receiver gain toward that transmitter, total in-band receiver noise and required SINR. Add interferers with direction-specific EIRP and receiver gain. Optional `rejection_dB` reduces each unwanted signal before adding its linear power to the noise. This narrowband model assumes independent sources and the same propagation frequency. It excludes receiver compression, intermodulation and spectral filtering beyond the user-supplied rejection.

Paths use free-space loss. To add diffraction to any path, supply an `edge` with distance from the transmitter along the line of sight and signed height above that line in metres. The calculation uses the isolated knife-edge approximation in [ITU-R P.526, section 4.1](https://www.itu.int/dms_pubrec/itu-r/rec/p/R-REC-P.526-16-202511-I%21%21PDF-E.pdf#page=22). It assumes small diffraction angles and neglects reflections and other obstacles.

For distances below the larger of two wavelengths and twice the squared center-to-center aperture diameter divided by wavelength, the receiver margin verdict is withheld. Check element dimensions and the receiver and interferer apertures separately. Reported margins are screening estimates.
