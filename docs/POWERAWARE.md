# Shared-rail timing experiment

Run the [synthetic example](../examples/poweraware.json) from the project root after generating the strobe channel.

```powershell
python -m emlab pair examples/pair_wideband.json -o runs/strobe
python -m emlab poweraware examples/poweraware.json -o runs/poweraware
```

Four of the eight drivers switch synchronously. The others use independent starting states of the same PRBS. The example intentionally samples late at +68 ps. At 128 samples per data UI the quiet eye clears the mask by about 19.54 mV. The shared RLC network predicts a peak TX droop of 166.01 mV and a peak TX-to-RX return shift of 47.83 mV. Seven eyes violate the mask and the worst margin is -7.61 mV. The same seven fail at 64 and 256 samples per UI. The figures are numerical examples with illustrative current charges, impedance and sampling phase. Set `training_ps` to 27 and rerun as a timing sensitivity check.

## Current and impedance

Supply a [lumped PDN](PDN.md) under `pdn`, with only its named ports and series RLC branches. Specify the TX and RX differential rail ports from their local power to their local ground. The `return_port` must measure TX ground relative to RX ground. Both supplies use the same nominal `supply_V`. Represent the AC power source by its output impedance to the reference, including its DC resistance. There must be a DC reference path for every node.

For each DQ specify a binary `seed` of length `prbs_order` (defaults to all ones), or an explicit binary `pattern` including both levels. All patterns have equal length. At each transition, including wrap-around, the driver draws a Gaussian pulse centered on the transition boundary. Its width is `pulse_sigma_ps` and its integral in A·ps equals `rise_pC` or `fall_pC`. A DQ can override either global charge. All DQ pulses draw current at `tx_port`. Use measured effective charges if available.

Optional extra loads are periodic piecewise-linear current histories. For a cycle of 4,000 ps, this example adds a varying receiver demand.

```json
{"current_profiles":[{"port":"RX","pwl_ps_A":[[0,0.1],[500,0.3],[1200,0.1],[4000,0.1]]}]}
```

The solver applies the PDN incidence matrices directly at every discrete Fourier bin. Positive current is a sink. Voltage deviations equal -Z times the current vector, including transfer impedances. At DC the solver opens series capacitors and retains inductor shorts. The inverse transform gives the periodic steady state. Check that the RLC model remains credible over the significant current spectrum. Refine time sampling and vary the pattern before drawing conclusions.

## Signal path and limits

Use the [timing path format](TIMING.md) with a single-ended positive or negative leg, an S2P file, or delay alone. The signal file must include a real DC term and reach data Nyquist. The quiet source is the filtered bipolar NRZ signal x multiplied by half the nominal supply. The additional source voltage is (1+x)/2 times TX rail deviation plus the TX-to-RX ground shift. The solver propagates their sum through the loaded linear voltage transfer and subtracts half the RX rail deviation. This assumes an ideal half-supply reference and normalized divider gain. Both signal and ground disturbance see the same transfer. No explicit common-mode conversion model is used.

The strobe determines a fixed sampling center for both runs, including half a UI and `training_ps`. Each single-ended trace is compared against a rectangular aperture extending from -`setup_ps` to +`hold_ps` with thresholds ±`threshold_mV` around local Vref. A negative vertical margin indicates a violation. The report overlays the quiet and switching envelopes. `transient.csv` records current and voltage deviation for each port in the summary's order. `sweep.csv` contains one-sided peak current and voltage spectra, including the DC term.

This is a one-way engineering estimate. Voltage feedback into current draw, detailed pin and package coupling, separate rising and falling DQS behavior, rail-sensitive strobe jitter, nonlinear buffers and protocol checks remain outside scope. The [tests](../tests/test_poweraware.py) compare DC feed and return with a resistive solution, one loaded Fourier component with the independently swept PDN, and pulse charge with the stated integral.
