# Single-channel AMI analysis

Run the [synthetic fixture](../examples/ami.json) with

```sh
python -m emlab ami examples/ami.json -o runs/ami
```

The JSON study selects causal FIR reference models. The generic DDR5 controller uses transmit emphasis, the DRAM applies a two-tap receive filter and clock_register inserts one UI plus a small postcursor. Identity bypasses filtering. These synthetic coefficients are for host regression. They omit package loading, analog drivers, ODT, training and clock regeneration. They do not represent vendor parts.

Enter a single causal channel as discrete convolution weights at samples_per_ui samples per symbol, including any propagation delay as leading zeros. Unity gain has sum one. Use rate_mtps in millions of transfers per second. The host uses NRZ values plus and minus level_V. noise_rms_V is positive Gaussian noise at the decision point in the statistical calculation. The transient uses the exact bits with zero prehistory and no random noise.

The host passes the channel through TX Init and RX Init in sequence. The best sample maximizes cursor amplitude minus absolute residual ISI across phases. Estimated BER enumerates up to eight strongest interferers and replaces the remaining independent binary terms with Gaussian noise of equivalent variance. GetWave runs in blocks of block_ui symbols with state carried across calls. For dual models the transient applies TX GetWave, the raw channel and RX GetWave once each. The reported difference compares this waveform with convolution by the combined Init impulse. Adaptive filters can legitimately differ. Check impulse.csv and transient.csv for startup and truncation effects.

## Native interface for trusted Python callers

Use an explicitly supplied, trusted native library handle with a matching architecture and ABI. Native code executes with the caller's permissions. JSON and the workbench accept only the built-in presets. See [IBIS 7.2 section 10.2.3](https://ibis.org/ver7.2/ver7_2.pdf#page=220) for the function interface.

```python
from emlab import ami

def analyze(settings, tx_library, rx_library, tx_tree, rx_tree):
    tx = ami.Native(tx_library, tx_tree, getwave=True)
    rx = ami.Native(rx_library, rx_tree, getwave=True)
    return ami.run(settings, tx, rx)
```

Pass ctypes.CDLL handles and complete ASCII input parameter tree strings supplied by the user. The model arguments replace preset choices. Both models must return Init impulses. Set getwave=False for an Init-only TX or for both endpoints. GetWave-only models, dual TX with Init-only RX, aggressors and automatic parameter parsing are unsupported. The adapter scales discrete weights by inverse sample interval for continuous impulse samples and converts back after Init. Receiver clock times are recorded but decisions use the Init sample phase. Models must support arbitrary block sizes including the final partial block. The host closes initialized sessions even on processing failure.

[Regression tests](../tests/test_ami.py) use in-process ABI callback fixtures and analytical NRZ results. External vendor libraries have not been validated.

## Use a differential network

Run `python -m emlab ami examples/amilink.json -o runs/amilink`. Set channel to a file and four one-based port indices in near positive, near negative, far positive, far negative order. The study uses matched SDD21 with other ports terminated. It requires DC and coverage through symbol Nyquist. Supply enough samples to unwrap phase across the physical delay.

A linear phase fit removes bulk delay before interpolation. A cosine taper on the final fifth of usable bandwidth reduces ringing. Sample delay includes four UI of guard time for the band-limited precursor. The channel occupies at most 124 UI, leaving four UI at the end of the Init buffer for endpoint filters. Inspect network.guard_ps, discarded_norm_fraction and impulse.csv. Increase sweep resolution and bandwidth to check sensitivity. The fit cannot recover aliased phase or establish causality.
