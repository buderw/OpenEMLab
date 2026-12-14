# Filter and impedance matching synthesis

Run `python -m emlab filters examples/filters.json -o runs/filters` from the project root. The [example](../examples/filters.json) compares three fourth-order Butterworth realizations with a first-order charge-sharing stage at the same 1 MHz cutoff. It also computes a separate 50 Ω to 100 Ω match at 100 MHz. Each circuit has its own deck. The filter and match are independent design problems.

## Prototypes

Set `order` to 1 through 10, `cutoff_hz` to the desired half-power frequency, and `sample_hz` to 2.05 through 10000 times the cutoff. The common frequency grid extends up to the lower of ten times the cutoff and 49% of the sample rate. The reported phase uses the unwrapped transfer angle. The example's passive, digital and switched responses are −3.0103 dB at cutoff. The finite-bandwidth active model reaches −3.0132 dB.

| Output | Synthesis and interpretation |
|---|---|
| `passive.cir` | Series-first LC ladder using Butterworth prototype coefficients 2 sin((2k−1)π/(2n)), terminated at both ends in `reference_ohm`. The normalized forward power-wave response follows from cascaded ABCD matrices. With the 2 V AC source the load voltage equals that normalized response. |
| `active.cir` | Equal-resistor unity-gain Sallen-Key stages in increasing Q, preceded by an RC follower for odd orders. Set `active_r_ohm` and the follower gain-bandwidth product `gbw_hz`. The analytical transfer includes the feedback capacitor and a one-pole open-loop model with DC gain 100000. The last outN node is the output. |
| `digital.json` | Discrete-time Butterworth low-pass implemented as cascaded second-order sections at `sample_hz`. Use the listed coefficients directly with SciPy's sosfilt. The coefficients assume floating-point arithmetic. |
| `switched.cir` | A single flying capacitor samples the source and then shares charge with `hold_f` during nonoverlapping clock phases. The settled output obeys y[k] = a y[k−1] + (1−a) x[k], with a equal to the hold capacitance divided by the sum. The synthesized ratio sets the half-power point of this recurrence. The deck includes switches and a sinusoidal transient stimulus. |
| `matching.cir` | L-section between positive real `source_ohm` and `load_ohm`. The shunt element faces the larger resistance. Set `match.topology` to lowpass or highpass and `match.frequency_hz` to the desired match. Equal resistances use a direct connection. |

The named resistance and capacitance settings are in SI units. Defaults are 50 Ω reference, 1 kΩ active stage resistors, gain bandwidth 200 times cutoff and 100 pF hold capacitance. The result includes component values, normalized cutoff gains, the maximum passive magnitude error against the analytic prototype and the magnitude of the input reflection at the match frequency. `sweep.csv` contains the complex responses of the four filters. A separate chart covers the match from one tenth to ten times its center frequency.

## Validation and scope

[Tests](../tests/test_filters.py) replay the passive and matching decks with the built-in [circuit solver](CIRCUIT.md), verify digital coefficients by filtering a discrete impulse, solve individual active stages with nodal equations and check the switched stage by direct charge updates. Use an external SPICE simulator for controlled sources and switch models. External deck correlation remains outstanding.

Use ideal synthesized values as starting points. Check available component values, parasitics, coupling, termination accuracy, finite amplifier drive, stability and tolerances before layout. The sampled charge-sharing model assumes full settling, an unloaded output and ideal sampling. Its sampled phase excludes clock phase offset. It omits folding of out-of-band signals, charge injection and noise. No fabrication or device-specific accuracy is claimed.
