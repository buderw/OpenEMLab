# AC power distribution impedance

The PDN worker estimates how much a small current disturbance at a load or board port changes its own voltage and voltages at other ports. It solves a linear lumped network supplied in JSON. All component values in the [example](../examples/pdn.json) are illustrative.

```powershell
.venv\Scripts\python.exe -m emlab pdn examples/pdn.json -o runs/pdn
.venv\Scripts\python.exe -m pytest tests/test_pdn.py -q
```

The example includes a regulator output impedance, separate power and return plane branches, a bulk capacitor, four board capacitors, package supply and return inductances, and die capacitance. Its 801 logarithmic samples give a die impedance peak of approximately 532 mΩ near 66.49 MHz. The magnitude of the board-to-die transfer impedance at that sample is approximately 187 mΩ. These peaks exceed typical values in other parts of the example sweep. Increase `points` and narrow the frequency range around a suspected resonance before using its frequency or magnitude.

## Network definition

| JSON field | Meaning |
|---|---|
| start_hz, stop_hz, points | Strictly positive frequency endpoints in Hz and integer sample count ≥ 2. |
| ports | Ordered measurement pairs. Each needs a unique name, positive node and negative node. |
| target_ohm | Optional constant magnitude ceiling for every driving impedance. A port may override it. |
| branches | Named connections from one node to another. Every node must belong to the same connected network. |
| r_ohm, l_h, c_f | Series resistance in Ω, inductance in H and capacitance in F. Omitted or zero values exclude that element. At least one value must be positive. |
| parallel | Optional count of identical, independently mounted copies of the entire series branch. |

A branch representing a decoupling capacitor uses `r_ohm` for ESR, `l_h` for ESL plus any unique mounting inductance and `c_f` for effective capacitance at operating bias. Model shared vias and traces as separate series branches so increasing the count does not divide shared impedance. Use a separate return branch when ground inductance matters. Supply sources are held at AC zero through their small-signal impedances.

The first port's negative node fixes the arbitrary potential reference. All port voltages are differences between their own two nodes. The solver injects a unit AC current into one positive terminal at a time and removes it from the paired negative terminal. Other measurement ports are open, with their physical network branches still connected. The phasor convention is exp(+jωt).

## Outputs

- **report.html** contains offline magnitude, phase and transfer plots. Logarithmic frequency axes display Hz.
- **summary.json** gives per-port sampled maxima, minima, target margins, failing ranges and solver diagnostics. Margin is the minimum of target minus magnitude at each sample, in ohms. Negative means the sampled sweep exceeded the ceiling. Failing ranges run from the first to last failing sample. They do not estimate crossings between samples.
- **sweep.csv** preserves real part, imaginary part, magnitude and principal phase of every matrix entry. In `Z_2_1_real_ohm`, port 2 senses voltage and port 1 drives current. Numbering starts at 1 and follows `port_order`.

A first-pass target can be set from the available dynamic voltage budget divided by an assumed current step. For example, 25 mV divided by 1 A gives 0.025 Ω. Allocate DC drop and regulator tolerance separately. A frequency-independent target does not predict the peak transient droop of an arbitrary switching waveform.

## Method and checks

The solver uses branch currents and node voltages as independent complex unknowns. Given reduced node-to-branch incidence B, node-to-port incidence P and diagonal series impedances D, it solves

```text
[ 0    B ] [ V ]   [ P ]
[ Bᵀ  −D ] [ I ] = [ 0 ]
Zports = Pᵀ V
```

The API call `emlab.pdn.sweep(spec)` returns frequency in Hz, complex Z indexed by frequency, sense and drive, and a diagnostics dictionary. It checks nodal current balance, branch voltage residuals, reciprocity and the minimum eigenvalue of the Hermitian part of the sampled impedance matrix. The test suite covers series resonance, a capacitor bank, both signs of a transfer impedance, the low-frequency DC limit, target masks and report export.

Use this model where the lumped approximation is defensible. It does not infer values from PCB geometry or model plane modes, mutual coupling, distributed propagation, nonlinear regulator dynamics, simultaneous switching or component bias dependence. Use measured or extracted component values over their valid frequency bands. If a DC loop estimate is used as one equivalent resistance, omit the corresponding separate copper losses to avoid double counting.
## Frequency-dependent target

Use a scalar target in ohms or set `target_ohm` to an object such as `{"frequency_hz":[1000,1000000,500000000],"ohm":[0.01,0.02,0.05]}`. The frequency axis must be positive and strictly increasing. The mask must span the study. A port-specific target overrides the global target. The solver interpolates impedance linearly against log frequency, then checks only the sampled points. Include the breakpoints in the grid or refine it to avoid missing narrow violations.

## Select decoupling capacitors and mounting sites

Run `python -m emlab pdn examples/decaps.json -o runs/decaps`. This [illustrative study](../examples/decaps.json) supplies three board sites, one package site, three parts and two driving impedance masks. The search evaluates 125 legal populations including the empty one. Twenty-one meet both sampled masks. The least expensive passing solution places 4.7 µF at C1 and 100 nF at PKG1 for eight cents, reducing the largest ratio of magnitude to mask from 15.744 to 0.857. Both ports also passed a separate 4,001-point sweep of that population.

Add a `decap_search` object to a connected network with at least one targeted port.

| Setting | Definition |
|---|---|
| max_count, budget_cents | Nonnegative integers limiting new parts and total additional part cost. Fixed branches are always present and excluded from both limits. |
| parts | List of up to 32 unique names with positive effective `c_f`, integer `cost_cents` and optional `r_ohm` and `l_h` for series parasitics. |
| sites | Up to 16 named positions. Each connects `from` and `to` two distinct existing nodes. Its name must be unique among sites and fixed branches. Each accepts one part or stays empty. |
| sites[].parts | Optional list of compatible part names. Defaults to all parts. |
| sites[].mount_l_h, sites[].mount_r_ohm | Optional series mounting inductance and resistance added to the installed part. Include any shared impedance separately in the fixed network. |

Every legal population gets a full network sweep. Passing requires every targeted port to stay at or below its ceiling on the sampled grid. The search minimizes cost, then count, then worst magnitude-to-target ratio among passing populations. If none pass, it warns and returns the lowest worst ratio with cost and count as tie breakers. Equal candidates retain enumeration order by input site and alphabetical part name. Transfer impedances and untargeted ports are reported but excluded from scoring. An invalid or singular network aborts the search.

The report overlays baseline driving magnitudes and plots the lowest achievable worst ratio at each available budget. The file `populations.csv` records cost, count, limiting port and frequency, worst ratio, pass flag and selected parts for every legal population. The summary, diagnostics and `sweep.csv` correspond to the selected population. For a denser verification, copy each `decap_search.selected[].branch` from the summary into the study's `branches`, remove `decap_search` and increase `points`. The Python entry point `solve(spec)` runs selection. The lower-level `sweep(spec)` evaluates only explicit branches.

Search is limited to 4,096 legal populations and a dense matrix work estimate of 10⁹ units summed across all trial frequencies. Narrow the part list, number of sites or count limit if the search is rejected. Site connectivity and parasitics are user inputs. The optimizer has no board geometry, component packing, bias curves, supply chain or tolerance model. A sampled pass can miss a narrow resonance.
