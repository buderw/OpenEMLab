# Device and receiver screening

## IBIS output corners

Run `python -m emlab ibis examples/buffer.json -o runs/buffer`. The [synthetic file](../examples/buffer.ibs) exercises a deliberately narrow input subset. It is a numerical fixture, without certification as a production device model.

Provide one component, a pin table, an explicit non-inverting Output model, C_comp, Voltage Range, Pullup and Pulldown data, and End. Specify the component reference on a KiCad board to associate named SMD pad numbers with pin rows. Inspect the reported signal names and model choices before using a pin. The component identity comes from the user. There is no automatic manufacturer lookup.

The [IBIS I/V convention](https://www.ibis.org/ver4.1/ver4.1_wip/ver4_1.pdf#page=44) defines positive currents into the component. The model evaluates the pulldown at pin voltage and the pullup at supply minus pin voltage. Tables must be monotone and span the operating range. Specify `corners` as a subset of typ, min and max when a column is unavailable. The solver rejects missing selected values and unsupported keywords such as clamps.

The artificial load is a resistor to a chosen fraction of supply and a capacitor in parallel with C_comp. Static endpoint voltages solve current balance. During each transition the model linearly blends driver currents over user-supplied rise and fall intervals and solves capacitor current with backward Euler. Increase steps to check time resolution. Package and pin parasitics, ramps in the source file, measured transition waveforms, receiver clamps and distributed lines are excluded. Keep this study separate from the linear channel timing results.

The demo produces swings of 0.611 V typical, 0.525 V minimum-column and 0.690 V maximum-column. [Tests](../tests/test_ibis.py) cover an analytical resistor divider and an RC step.

## Receiver equalization

Run `python -m emlab receiver examples/receiver.json -o runs/receiver` after generating the channel library. Specify a single [timing path](TIMING.md). Training compares 37 sampling offsets around the estimated bit center and up to 256 combinations of one to four feedback coefficients. Each tap list must include zero. Each bit decision uses the previous hard decisions. One pattern warms up the feedback register, then the next repetition supplies the error count and minimum signed decision distance.

The search first minimizes errors and then maximizes margin. Among ties it favors smaller coefficients and offsets. The zero-tap baseline independently chooses its best training phase. Both settings are frozen for the longer validation pattern. The [example](../examples/receiver.json) improves the worst normalized validation margin from 0.854 to 0.889 on 1,023 bits. Its zero observed errors do not characterize rare events. The model omits noise, jitter and clock recovery. It does not run vendor AMI code.
