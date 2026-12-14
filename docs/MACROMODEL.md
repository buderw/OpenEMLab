# Four-port rational macromodels

Generate a small full-wave coupon and fit a circuit equivalent from the project root.

```sh
python -m emlab pair3d examples/pair3d.json -o runs/pair3d
python -m emlab macromodel examples/macromodel.json -o runs/macromodel
```

The example uses six synthetic field-solver samples between 0.5 and 5 GHz. With the pinned dependencies the fit produces 12 states and a peak absolute complex S error near 0.00251 after passivity enforcement. This is an in-sample check. Collect an independent denser sweep and check the intended operating band before using the model for engineering decisions.

## Fit and verification

* Supply a [Touchstone file](TOUCHSTONE.md) in `file`. Use `order` for a four-port selection and optional `z0_ohm` for equal real reference normalization. Unselected ports remain matched. The four ports must be reciprocal to an absolute tolerance of 1e-8. The input is symmetrized within this tolerance.
* Select initial `real_poles` and `complex_pairs`. The total order, real count plus twice the pair count, must be 1 to 24 and below the sample count. Supply 4 to 10001 samples. The implementation uses scikit-rf 2.3.0 vector fitting with a common set of poles and no constant or proportional feedthrough. The initial fit constrains DC when present for orders above one.
* The strictly proper state-space realization must be stable. The solver checks its frequency response against the pole-residue fit. It runs scikit-rf's reciprocal half-size passivity test and records violating bands in Hz, with null indicating an unbounded end. The default `enforce: true` applies residue perturbation if needed using 401 samples. This can change DC. It fails the study if the post-check still finds violations. Set `enforce` to false only to inspect an uncorrected fit.
* Review both the initial and final errors. Enforcement can distort a model, especially for long delays or sparse data. Check solver warnings for convergence issues. A stable rational fit is causal by construction but cannot verify that the measured channel was causal or recover missing band information. A passing numerical check does not guarantee accuracy or circuit stability under arbitrary loads.

## Results

The report compares differential transmission and reflection, full-matrix error and the largest singular value. `sweep.csv` includes all 16 fitted complex responses. `model.cir` is an external SPICE subcircuit named OpenEMLab4. It exposes four pairs in order p1, p1_ref through p4, p4_ref. Connect each reference pin to its physical return. The synthesis uses controlled sources beyond the built-in [circuit subset](CIRCUIT.md). Regression tests check the generated interface. No external simulator correlation has been performed.

The `state.json` matrices use seconds, with incident power waves a and outgoing power waves b in square-root watts. The state derivative equals A x + B a and b equals C x + D a. The exported `transient.csv` contains all waves for a smooth differential pulse. Supply an optional `drive` object containing `time_ps` and `incident` arrays for custom replay. Use 2 to 50000 uniformly spaced times starting at zero and one row of four incident waves per time. Initial state is zero. The solver linearly interpolates the incident waves between samples. The example pulse and any finite-time drive can excite out-of-band dynamics.

Reuse the exported state without refitting from Python.

```python
import json
from pathlib import Path
from emlab.macromodel import replay, frequency_response

state = json.loads(Path("runs/macromodel/state.json").read_text())
s = frequency_response(state, [1e9, 2e9])
waves = replay(state, {
    "time_ps": [0, 20, 40],
    "incident": [[0, 0, 0, 0], [1, -1, 0, 0], [0, 0, 0, 0]]
})
```

[Regression tests](../tests/test_macromodel.py) include a known one-pole transfer function, held-out frequencies, an analytical step response, correction of an intentionally nonpassive model, and invalid input rejection. The state export uses the private scikit-rf adapter `_get_ABCDE`. Recheck that adapter when upgrading the dependency.
