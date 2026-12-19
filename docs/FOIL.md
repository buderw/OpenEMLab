# Foil boundary and parallel-plate line

Run the [synthetic example](../examples/foil.json) from the project root.

```sh
python -m emlab foil examples/foil.json -o runs/foil
```

Model two facing semi-infinite nonmagnetic conductors. Specify mean separation, width and length in mm. Use real er and constant tan_delta. Each face can have independent material properties and a different model. Bulk conductivity defaults to 58 MS/m. Frequency is in Hz with the exp(j omega t) convention.

* smooth gives the classical skin impedance (1+j) divided by conductivity and skin depth.
* groiss multiplies the full smooth impedance by 1 + exp(-(delta/(2s))^1.6), where delta is skin depth and s is RMS height. Zero roughness gives unity. The factor saturates at two. See [HFSS online help, technical notes](https://www.ece.uprm.edu/~rafaelr/inel6068/HFSS/hfss_onlinehelp.pdf#page=1812). Use this empirical approximation in the frequency domain.
* gradient models a Gaussian height distribution. Conductivity equals the bulk value times the normal cumulative distribution of inward depth divided by RMS height. The solver transforms the bulk impedance outward through homogeneous midpoint slices over plus or minus four RMS heights. It subtracts the outer four heights of magnetic inductance to refer the result to the mean plane. Check convergence by doubling layers and compare with measured data. This is an approximate conductivity profile. It omits lateral texture and displacement current inside the transition.
* linked reuses a previously exported face. For example, replace the upper object with `{"model":"linked","file":"runs/foil/impedance.json","face":"upper"}` and run in a separate output folder. Linear interpolation of complex surface impedance requires full frequency coverage.

The wide-plate approximation sums both surface impedances with the magnetic gap term to determine per-length series impedance. Shunt admittance uses the mean gap. Use geometry with small roughness compared with gap, small gap compared with width, and conductor thickness well above skin depth. Edge fringing, radiation, finite foil coupling and higher modes are omitted.

Inspect sweep.csv for attenuation and phase per meter, impedance.json for reusable boundary data and channel.s2p for the uniform line with the requested real reference resistance. [Tests](../tests/test_foil.py) cover smooth and empirical formulas, mesh refinement, linked replay and sampled line passivity.

## Differential pairs and bundles

The same surface model is available in pair and bundle studies. Use `{"model":"gradient","rms_um":0.6,"layers":128}` or `{"model":"groiss","rms_um":0.6}` as trace_roughness, plane_roughness or a face_roughness entry. These settings take conductivity from the study resistivity. The excess sheet impedance vanishes at DC. Linked files remain specific to the parallel-plate solver.
