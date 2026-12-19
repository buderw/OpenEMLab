# Electric machine transient

Run the [synthetic three-stage drive](../examples/electromotor.json) with

```sh
python -m emlab electromotor examples/electromotor.json -o runs/electromotor
```

## Switch characterization

Supply at least three rows of temperature in degrees C, current in A and voltage drop in V, including nonzero currents at two distinct temperatures. The least-squares fit minimizes voltage residuals using V = I (R25 + slope (T - 25)). Inspect the fit RMS, range and resistance at the prescribed switch temperature. Two identical conducting switches are in series with the winding. The model assumes symmetric bidirectional conduction and a constant device temperature inside the supplied data range.

## Motion and coupling

The rotor imposes a sinusoidal radial field with the supplied peak and pole pair count. An ideal controller aligns the axial current sheet with that field at every angle. The positive half-waves carry active turns times winding current, summed around the circumference. Integrating magnetic shear over the cylindrical gap gives a torque constant equal to pi times radius times active length times peak field times active turns divided by two, using SI dimensions. Back EMF uses the same constant times angular speed. This reduced model prescribes the field harmonic and omits detailed pole geometry, saturation, cogging and drive commutation ripple.

Each drive segment holds voltage and signed load torque constant for its integer step count. Positive load torque subtracts from motor torque even at negative speeds. The implicit midpoint rule advances winding current and rotor speed simultaneously. Angle integrates midpoint speed. Optional initial speed and current default to zero. Refine the step while increasing segment counts proportionally until peaks and timing stabilize.

Inspect `transient.csv` for winding current, rotor speed, unwrapped angle, torque and induced voltage. Energy error subtracts winding and bridge losses, viscous friction, load work and the change in magnetic and kinetic energy from electrical source work. Negative source work represents regeneration into an ideal bidirectional supply. The model excludes device limits and protection.

[Tests](../tests/test_electromotor.py) check parameter recovery, torque, energy closure, regeneration and second-order convergence to the exact matrix exponential.
