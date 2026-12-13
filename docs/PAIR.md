# Differential pairs, cascades and time-domain reflectometry

Run from the OpenEMLab project directory using the project Python environment. These commands write files without opening windows.

```powershell
.venv/Scripts/python.exe -m emlab pair examples/pair_wideband.json --rate 6400 --tdr-ps 80 -o runs/pair_wideband
.venv/Scripts/python.exe -m emlab pair examples/pair_stripline.json --rate 6400 -o runs/stripline
.venv/Scripts/python.exe -m emlab cascade examples/cascade.json --rate 6400 --tdr-ps 80 -o runs/cascade
```

The output channel.s4p uses single-ended ports in near+, near−, far+, far− order. Reference planes sit at the ends of the model. With 50 Ω single-ended references the differential reference is 100 Ω and the common reference is 25 Ω. At 6400 MT/s the Nyquist marker is 3.2 GHz. This frequency alone cannot establish timing compliance.

Read Sdd21 as forward differential transmission, Sdd11 and Sdd22 as differential reflection, and Scd21 as differential input converted to common output at the far end. The signed trace in dB is 20 log10 of magnitude. The insertion and return losses in the report use its negative. Larger return loss means less reflection. Lower insertion loss means more transmission.

## Pair study

Copy examples/pair_wideband.json for a straight symmetric microstrip or examples/pair_stripline.json for an embedded pair. Both traces have the same rectangular cross section.

| Input | Meaning |
|---|---|
| kind | microstrip or stripline. See [dielectric layers and foil models](MATERIALS.md) for multiple plies, coatings and conductor settings |
| width_mm, gap_mm | Trace width and clear edge-to-edge gap |
| thickness_mm, length_mm | Copper thickness and uniform length. Zero thickness requires zero resistivity |
| height_mm | Trace underside to bottom reference surface |
| top_height_mm | Stripline only. Trace top to upper reference surface, defaulting to height_mm |
| er, tan_delta | Relative permittivity and dielectric loss tangent. The latter defaults to zero |
| rho_ohm_m | Resistivity, default 1.724e−8 Ω m. Set to zero for perfect conductors |
| dielectric_model | constant by default. Choose wideband for time-domain work |
| reference_hz, relaxation_low_hz, relaxation_high_hz | Wideband only. Defaults of 1 GHz, 1 kHz and 1 THz respectively. Use laminate data where available |
| z0_ohm | Positive real single-ended reference, default 50 |
| start_hz, stop_hz, points | Linear sweep, default 0 to 20 GHz over 401 samples. Alternatively supply frequency_hz as a list of increasing samples |
| cells_per_height, padding_heights | Nominal resolution and outer-domain extension, default 16 and 10. Increase each independently to check convergence |
| include_fields | True adds half-domain potential_v matrices to each mode in model.json. Rows follow mesh.y_mm from the bottom up and columns follow mesh.x_mm from the center outward |

### Equations and limits

The 2D bilinear finite-element solver evaluates electric potential on a graded rectangular mesh with element boundaries at each material interface. The reference planes are grounded. Remote side and open-air boundaries have zero normal flux. Each half-domain contains a +1 V trace. Mirroring the potential with equal sign produces even excitation. Reversing the sign produces odd excitation. Charge reactions give each mode's capacitance C per conductor. A vacuum solve gives C₀ and the external inductance L = 1/(c² C₀). The nominal differential impedance is twice the odd-mode value √(L/C), and the common impedance is half the even-mode value. The nominal transit time is length × √(LC). Loaded group delay can differ.

For smooth conductors, the normalized vacuum surface charge squared is integrated on the trace and reference planes to estimate skin-effect weighting. The trace internal impedance per metre interpolates as √(Rdc² + 2j Rskin²). Each plane contributes a surface impedance proportional to (1+j)√f. Optional roughness models correct the trace and plane impedances separately. DC reference-plane resistance, plating, glass weave, launches, vias, bends, radiation and higher-order modes are excluded. This is an engineering estimate for a uniform section. Verify losses with coupon measurements and independently refine the mesh near corners.

The [wideband dielectric model](https://scikit-rf.readthedocs.io/en/latest/api/media/generated/skrf.media.definedAEpTandZ0.DefinedAEpTandZ0.html) uses logarithmically distributed Debye relaxations. At the reference frequency the complex permittivity is εr(1−j tan δ) for exp(+jωt). Microstrip dispersion uses a first-order correction with the fraction of electric energy in the substrate fixed at the reference frequency. The constant model fixes εr and loss tangent across the sweep and is unsuitable for precise broadband timing.

Each mode records series R and X, shunt G and frequency-dependent C, plus attenuation α and phase β. Modal transmission and reflection follow the uniform transmission-line ABCD equations, including the DC series-resistance limit. The even and odd scattering matrices are rotated back into single-ended ports. A perfectly symmetric pair has zero mode conversion by construction.

### Verification

For a lossless centered stripline with zero thickness, width 0.10 mm, gap 0.15 mm, ground separation 0.24 mm and εr 3.8, the [coupled-stripline elliptic integral relations](https://pbc.gda.pl/Content/31443/phd_zmuda_marek.pdf#page=177) give 53.783 Ω odd and 59.524 Ω even per conductor using the solver vacuum constants.

| Cells per height | Odd error | Even error |
|---|---:|---:|
| 8 | 1.51% | 1.28% |
| 16 | 0.53% | 0.46% |
| 32 | 0.20% | 0.18% |

These checks cover one ideal geometry. They give no accuracy bound for copper or dielectric losses.

## Cascade study

Sections connect from the source toward the receiver. All file paths resolve from the working directory. Specify a single source per segment.

```json
{
  "z0_ohm": 50,
  "segments": [
    {"pair_file": "examples/pair_wideband.json"},
    {"file": "runs/stripline/channel.s4p", "order": [1,2,3,4]},
    {"delay_ps": [8,0]}
  ]
}
```

A pair object may also be placed directly under the pair key. The cascade overrides the pair's sweep and reference impedance. Without a top-level sweep, the first Touchstone section supplies the frequency grid. With no Touchstone sections, the default pair grid applies. The order array specifies the original one-based near+, near−, far+, far− ports. Network files must cover the sweep. Resampling uses linear interpolation in complex S and can increase apparent attenuation when phase changes quickly.

The delay section is a matched, lossless, reciprocal element with independent nonnegative delays in ps on the positive and negative legs. It can introduce mode conversion. The cascade uses scikit-rf four-port connections, preserving internal reflections. Physical changes of cross section may involve additional fringe fields and parasitics. Insert a separately measured or simulated transition where required. Avoid overlapping reference planes.

## Differential TDR and TDT

Use --tdr-ps with a positive Gaussian 10–90% rise time in ps. The solver integrates the inverse Fourier series of Sdd11 and Sdd22 for reflection and Sdd21 and Sdd12 for transmission. It retains the DC term, tapers the final 20% of bandwidth with a cosine, and sets the baseline in a pre-trigger interval. The input step midpoint defines zero time.

* Prefer a [uniform sweep from DC](https://scikit-rf.readthedocs.io/en/latest/skrf/generated/skrf.network.Network.step_response.html). At least 17 samples are required. When the first point lies within one frequency step of DC, its real part estimates DC with a warning. Wider gaps are rejected.
* A 50 MHz step gives a 20 ns unambiguous period. The displayed positive window extends to about 15 ns. Reduce frequency spacing until all echoes settle and repeat to check for wraparound.
* An 80 ps edge suits the included 20 GHz example better than a 35 ps edge. Padding increases plotting density. Only additional measured or simulated bandwidth improves resolution.
* Apparent differential impedance uses 2 Z₀ (1+ρ)/(1−ρ), where ρ is the reflected voltage step normalized to the incident amplitude. Echoes and losses affect this profile. A singular open-circuit response is omitted from the impedance chart while the reflection trace remains visible.
* Reflection time includes both outward and return travel. For a uniform line, estimated distance equals velocity times time divided by two. Transmission time is one-way. The first 50% crossing is reported only when the absolute DC gain is at least 0.1 and a crossing exists.

### Regression tests

```powershell
.venv/Scripts/python.exe -m pytest -q tests/test_pair.py tests/test_cascade.py tests/test_tdr.py
```

The tests cover modal convergence, matched phase, DC limits, reciprocity, passivity, dielectric dispersion, reconnection of a mismatched line, skew, port mapping, delayed loads, open and short handling and edge timing.
