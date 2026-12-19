# Harmonic balance and periodic small-signal response

Run the [nonlinear two-port example](../examples/harmonic.json) from the project root.

```sh
python -m emlab harmonic examples/harmonic.json -o runs/harmonic
```

The study shares device parsing and modified nodal equations with the circuit solver. Use a list of `devices` or one `file` containing a .cir deck. Supported devices are resistors, inductors, capacitors, ideal voltage and current sources and the built-in dideal diode. Specify a pair of nodes for the voltage `probe`. Ground is 0. PWL sources are unsupported.

All AC sources use the same positive `fundamental_hz`. Source amplitudes are peak values with phase in degrees, referenced to cosine. Specify 1 to 48 positive `harmonics`. The total number of Fourier unknowns, including DC and negative orders, is limited to 640. Increase the order and compare the probe spectrum and sidebands. Too few harmonics can produce large errors even with a tiny residual.

## Add an interconnect

The optional `network` object contains a Touchstone `file` and an ordered array of lowercase circuit `nodes`, one per single-ended port. All ports reference ground. The [synthetic two-port](../examples/harmonic.s2p) models a 10 ohm series resistance so the solution can be checked against a lumped resistor. Replace it with a passive S-parameter network of one to sixteen ports having a common real positive reference impedance. Supply real DC data and frequencies covering the largest harmonic plus the small-signal offset. The solver rejects missing DC, out-of-range queries and singular admittance conversion. Many RF extractions start above DC and need a separately justified DC model.

The solver interpolates complex S-parameters linearly, converts them to nodal admittance at each frequency and solves the network and circuit together. It assumes a fixed linear interconnect throughout the study. Review frequency resolution independently for long delays and sharp resonances.

## Read the results

The nonlinear solver evaluates diode currents on an oversampled cycle and projects them onto signed Fourier orders. Newton updates include the convolution with the time-varying differential conductance. The report shows waveform, harmonic peaks and, when defined, total harmonic distortion across retained orders. In `sweep.csv`, the first entry is DC. Subsequent entries are complex peak phasors.

Optional `sideband` settings apply a unit small-signal current entering the first `inject` node and leaving the second. Choose `offset_hz` above zero and below half the fundamental. The linearization uses the periodic operating point. Each row of `sidebands.csv` is the probe transimpedance at the offset plus an integer multiple of the drive frequency. Negative frequencies are retained. Conjugate those phasors when expressing them at positive frequencies. A linear time-invariant circuit produces only the offset response.

[Tests](../tests/test_harmonic.py) compare RC response, resistor substitution and a diode waveform and incremental conductance computed independently using the Lambert W function. This study does not establish operating-point stability or convergence with harmonic order.
