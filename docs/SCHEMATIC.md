# Schematic interface checks

Run `python -m emlab schematic examples/schematic.json -o runs/schematic` from the project root. The [synthetic netlist](../examples/schematic.json) contains two boards, a supply, a differential link with series resistors and one required bypass capacitor. Neither the parts nor the limits describe actual devices.

The demonstration intentionally crosses the two connector signals. Both expected paths fail. The capacitor's declared 1.8 V exceeds its derated rating of 1.625 V. Correct the signal mapping by mating like-numbered pins. With the same 65% policy, a replacement capacitor rated for 4 V would clear this example's voltage check. A real substitution requires checking the actual part characteristics and applicable design limits.

Open `report.html` to follow findings to their extended pin groups. The report and `summary.json` retain DC paths, extended groups, board-qualified net names and part models. Each line in `findings.csv` gives a finding code and JSON-encoded pin list and detail. Python callers can construct or modify the same dictionaries and call `emlab.schematic.solve(spec, out)`. Omit the output directory for an in-memory run.

## Describe parts and boards

Define a reusable local `library` indexed by the exact manufacturer part number (MPN). Each entry has a `pins` dictionary keyed by the pin ID, with the following supported `kind` values. Use volts for electrical limits. Preserve data-sheet revisions and operating conditions in optional model metadata. The program uses only supplied values and cannot authenticate the ratings.

| Kind | Required values and behavior |
|---|---|
| out | `vol_max`, `voh_min`, `min_V`, `max_V`. A fixed active driver with guaranteed logic bounds and specified output extremes. |
| in | `vil_max`, `vih_min`, `min_V`, `max_V`. The driver's low and high levels must satisfy the logic thresholds, and its extremes must stay in the allowed input interval. |
| source | `voltage_V`. An ideal fixed rail source. Use zero for ground. |
| supply | `min_V`, `max_V`. Requires exactly one DC rail source within the inclusive limits. |
| connector | A terminal that can mate to one connector pin on a different board. |
| passive | Non-driving terminal. See the series rules below. |
| nc | A reserved terminal which must remain unwired. |

The top-level `boards` dictionary maps board IDs to instance dictionaries keyed by reference designator. Each instance names its `mpn` and maps pin IDs to local net names under `nets`. A pin omitted or set to null is unconnected. Pins are mandatory unless marked `optional: true` or reserved. Supply an instance `symbol` mapping pin IDs to expected functions to check that symbol against the library. Pin addresses use `board.reference.pin`. Do not use dots in these three identifiers.

## Check interfaces

* `links` lists mated connector pin pairs. Identical net names on different boards are independent unless explicitly joined. A backplane can be represented by a third board.
* `buses` lists named groups with ordered `drivers` and `receivers` arrays. Each source must reach the corresponding destination and occupy its own conductor. For differential pairs, put positive first and negative second at both ends. The checker verifies polarity by the specified connectivity. It cannot infer intent from a signal name.
* Add a model-level `series` value to a two-pin passive part to trace through a `resistor`, `switch` or `capacitor`. A switch requires an instance-level boolean `closed`. Resistors and closed switches join DC and extended groups. Series capacitors join extended groups only. Set `path` to `extended` on a bus to allow capacitive paths for mapping. DC receiver and driver findings still apply. Leave shunts unmarked so a pull resistor or bypass capacitor will not merge rail and signal groups.
* To require an external two-pin component, add `"requires":{"mpn":"DEMO-C","to_V":0}` to a library pin. One terminal must be on the same direct copper group as the pin and the opposite terminal must reach the specified DC rail voltage.
* Optional model `ratings` specify positive absolute limits such as `{"V":2.5,"W":0.1}`. Each instance supplies matching `operating` magnitudes. The instance `derating` fraction defaults to 1 and multiplies every rating. Missing stress inputs produce findings. A diode can use explicit voltage or current stress ratings, but no diode conduction model is present.

These are static checks of declared pins and operating values. No schematic CAD import, device lookup service, external editor navigation, tri-state sequencing, bidirectional turnaround, waveform, impedance or current solve is included. A series resistance is treated as a connection for path tracing. No voltage drop is inferred. Use separate signal-integrity and DC studies to evaluate actual behavior.
