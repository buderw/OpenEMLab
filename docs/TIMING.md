# Source-synchronous timing experiments

[Unadjusted lane](../runs/timing/report.html) · [Adjusted lane](../runs/trained/report.html) · [Quantized training](../runs/training/report.html) · [Adjacent aggressor](../runs/xtalk/report.html) · [Layout audit](../runs/audit/report.html)

## What the examples test

The illustrative lane uses 6400 MT/s, a 156.25 ps unit interval, an assumed 35 ps Gaussian transmitter rise time, 18 ps setup, 14 ps hold and 6 ps uncertainty on each side. A normalized level must exceed +0.2 or fall below −0.2. These inputs belong to the example and are independent of any particular DRAM specification.

The strobe uses differential Sdd21 from the [wideband pair](../examples/pair_wideband.json). Each data bit uses one of the single-ended paths of that same four-port file, with its neighboring conductor terminated and a specified extra path offset. The eight channels are replicated synthetic paths. A different example uses a [KiCad byte lane](../examples/audit.json) and centerline flight times. The latter has no frequency-dependent loss model.

The nominal strobe shift of half a UI represents an assumed sampling relationship. Change sample_phase_ui to represent the effective launch-to-sample alignment, including controller phase shifts. Keep read and write studies separate. Use reverse on a path for the reverse propagation direction and supply the actual read/write source, package, rank and termination assumptions. A direction change by itself cannot model a complete memory transaction.

## Input options

* Set rate_mtps, rise_ps, setup_ps, hold_ps, uncertainty_ps and min_abs_level. Use samples_per_ui between 32 and 512 and prbs_order from 5 to 11. Longer patterns and higher resolution cost more memory.
* Every strobe and data path takes either a delay_ps or a file with optional added delay_ps. S2P uses the two specified ports. S4P defaults to differential mode. Use positive or negative mode for one single-ended conductor. The order array maps near+, near−, far+, far−. For larger Touchstone networks use four explicit one-based port numbers in order. Other modes or conductors are terminated at their reference impedances.
* source_ohm and load_ohm optionally set positive resistive terminations. Differential inputs take the full differential resistance. Loaded voltage is normalized to the ideal resistive divider. Flying lead, receiver capacitance and nonlinear effects need external channel or device models.
* training_ps shifts every sample. A per-bit deskew_ps shifts only that bit's sampling instant. Positive shifts move the sample later. The timing model never reduces skew modulo one UI when assigning bits to sample instants.
* The [crosstalk example](../examples/xtalk.json) adds a matched linear contribution from an explicitly selected neighbor. Set aggressors on a data path with file, shift_bits, amplitude and mode. Modes fext_to_positive and fext_to_negative drive the opposite conductor at the near end. Modes next_to_positive and next_to_negative observe near-end coupling. Reverse exchanges the ends. Use the correct input orientation for every contribution. PRBS phase and amplitude affect the result. Test multiple patterns before interpreting risk.

## Quantized strobe and per-bit training

The [training example](../examples/training.json) uses the same eight paths with two programmable delay ranges. From the project root run `python -m emlab.demo` to generate the strobe channel, or use the existing channel and run `python -m emlab timing examples/training.json -o runs/training`. The optional settings are

```json
{
  "auto_train": {
    "strobe": {"min_tap": 0, "max_tap": 16, "tap_ps": 3.125},
    "data": {"min_tap": -10, "max_tap": 10, "tap_ps": 2.5}
  }
}
```

These are integer **changes** from the starting delay codes. For a controller with legal codes 0 through 31 and initial code 8, set min_tap to −8 and max_tap to 23. Both axes must contain zero. Lock an axis by setting both bounds to zero. Each axis accepts at most 257 consecutive codes at positive pitch and the total shift must stay within ±2 UI. A positive adjustment samples later. If a device delays the incoming data instead, reverse that axis when mapping to hardware.

For each shared strobe code, the search independently optimizes each DQ sampler and takes the minimum across bits. This finds the best worst-bit margin because changing a sampler leaves the received waveforms unchanged. Ties favor small absolute per-bit changes, then small total per-bit movement and finally small absolute strobe changes. The algorithm intersects the valid fractions of each interpolated waveform interval over all pattern bits. Tap pitches can fall between waveform samples. Margins still use the stated time resolution, with a closed center charged one extra step in the sweep so a zero-budget test cannot pass it.

| Synthetic 6400 MT/s lane | Worst sampled margin |
| --- | ---: |
| Initial settings | −9.35 ps |
| Manual 31.907 ps shared shift | +22.39 ps |
| Automatic shared and per-bit delays | +41.92 ps |

At 128 samples/UI the example selects strobe tap 9 (+28.125 ps) and DQ0 through DQ7 taps −7, −5, −3, −1, 0, 1, 4 and 9. The resulting eyes and timing rows use those settings. The `training.sweep` shows the best per-bit choices at each strobe adjustment. The separate `phase_sweep` explores additional common movement with the selected deskews fixed and can extend outside the hardware range. An infeasible result retains the best attempted combination for inspection.

To check other patterns or corners with settings fixed, remove `auto_train`, copy `training.training_ps` to `training_ps` and copy each `training.data[name].deskew_ps` to the corresponding data path. Repeat at higher samples_per_ui to assess sensitivity. On this example, replaying the same delays at 256 and 512 samples/UI gives +41.92 ps for PRBS7. At 256 samples/UI, PRBS11 gives +41.65 ps. These checks leave device, voltage and temperature variation untested.

## Calculation and interpretation

1. Generate a periodic maximal-length NRZ pattern for data and an alternating pattern for the strobe. Smooth transitions with a Gaussian response. Transform the waveform to frequency space, multiply by complex channel gain, and transform back.
2. Remove bulk linear phase for through-path interpolation. Estimate missing DC from the first real component and truncate above the sweep. Inspect bandwidth warnings and repeat with smaller frequency spacing and more bandwidth. An inferred bulk delay can alias if sample spacing is too wide.
3. Locate the rising strobe zero crossing and apply the sample phase and training shift. Each bit's skew uses the corresponding quiet alternating waveform. Combine specified aggressors into the data waveform.
4. Superpose all bits over two UIs and compute the worst high and low envelopes. The report draws at most 128 traces per bit, while the envelopes use every bit. Measure contiguous valid time on each side of the sample. Subtract setup or hold and the per-side uncertainty. For an already closed sample, valid time is zero and the negative margin is a budget indication rather than the recovery distance.
5. Search a common adjustment across ±1 UI. The phase plot uses a finite observation window and a discrete grid. The shared adjustment estimate intersects the openings containing the original sample. It can be empty when the initial sample is closed. Re-run any adjustment against the original waveforms. The synthetic example moves from −9.35 ps worst margin to +22.39 ps after a 31.907 ps shift at 1.221 ps resolution.

The calculations omit jitter distributions, BER, voltage-dependent device behavior, Vref training, power noise, DQS duty-cycle distortion, preambles, device-specific masks and command scheduling. Complete DDR5 qualification requires device and controller models, actual topology, measured correlation and the applicable timing requirements.
