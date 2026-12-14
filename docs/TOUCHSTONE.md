# Extract a differential channel from Touchstone

Run from the project root.

```sh
python -m emlab network examples/multiport.s8p --order 1 3 5 7 --rate 6400 -o runs/multiport
```

This synthetic eight-port fixture has two coupled pairs. Select the **one-based** ports in near positive, near negative, far positive, far negative order. The order is mandatory for more than four ports. Four-port data defaults to 1 2 3 4. Always verify polarity and reference planes against the instrument or model.

| Path | Order | Original single-ended references |
| --- | --- | --- |
| Pair A through | 1 3 5 7 | 50 Ω |
| Pair B through | 2 4 6 8 | 60 Ω |
| Pair A near to pair B far | 1 3 6 8 | 50 Ω near, 60 Ω far. Supply `--z0 50` for a common reference. |

At 3.2 GHz, pair A has 1.9382 dB insertion loss, 20 dB return loss at each end and 50 ps group delay. These values follow from the synthetic 0.8 through magnitude, 0.1 reflection and linear phase. The 0.04 cross-pair coupling provides a separate check. Cross-pair Sdd21 describes differential crosstalk in that selection, so the generic through-channel insertion loss label requires care.

## What the result represents

All unselected ports are matched individually to **their own original reference impedances**. Their incident waves vanish. The selected scattering submatrix therefore describes the resulting four-port. OpenEMLab renormalizes only those four ports when a common target is given. If the selected references differ, provide a positive real target explicitly. The differential reference is twice that value and the common-mode reference is half.

The direct wave change solves `S′ (A + B S) = B + A S`, where `D = diag(sqrt(Zold / Znew))`, `A = (D + D⁻¹) / 2` and `B = (D - D⁻¹) / 2`. This works for an ideal through even when its open-circuit impedance matrix is singular.

The network study records original references, selected order, matched ports and renormalization in `summary.json` under `touchstone`. The exported `channel.s4p` and version 2 `channel.ts`, matrix tables, singular-value and reciprocity checks apply to the reduced channel. To model reflective loads or simultaneous drivers on other ports, a full network connection model is needed.

A [cascade](PAIR.md) segment or [timing](TIMING.md) path can reuse the same mapping.

```json
{"file":"examples/multiport.s8p","order":[1,3,5,7]}
```

A cascade uses the study's `z0_ohm` (50 Ω by default). A timing path can set its own `z0_ohm`. This small fixture reaches 6.4 GHz. A timing study at 6400 MT/s will warn about limited bandwidth.

The Python function `emlab.touchstone.write_v2(path, f, s, references)` also writes complete 4 to 4096 port arrays with full complex RI data and one positive real reference per port. Supply frequencies in Hz and an array shaped (frequency, output, input) already normalized to the requested references. The writer does not change the waves. The CLI export contains only the selected four ports.

## Accepted subset

The reader implements the single-ended S subset of the [IBIS Touchstone 2.0 specification](https://ibis.org/touchstone_ver2.0/touchstone_ver2_0.pdf), including legacy files.

* Use legacy `.sNp` or version 2.0 `.ts` and `.sNp` files with 4 to 4096 ports. A numbered suffix must agree with the declared port count. Use ASCII or UTF-8, including UTF-8 with BOM.
* Supply RI, MA or DB values with Hz, kHz, MHz or GHz units. The option line defaults to GHz, S, MA and 50 Ω. Each frequency starts on a new line and must increase. Analysis requires at least two samples.
* Version 2.0 accepts Full, Lower and Upper matrices, optional multiline `[Reference]`, mandatory frequency and port counts, `[Network Data]` and `[End]`. Triangular matrices assume reciprocity. The reader retains only the four-port sweep after processing each frequency record.
* Mixed-mode input, noise and information blocks, vendor port impedance comments, complex or frequency-dependent references, and non-S parameter files require re-export as conventional single-ended S with fixed positive real references. Two-port timing input uses its separate S2P reader.

Regression tests cover all three matrix layouts and numerical formats, reversed and nonconsecutive ports, malformed data, timing and cascade reuse, and real-reference changes compared with scikit-rf. These are synthetic checks. No VNA data was used.
