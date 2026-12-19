# Laminated busbar returns

Run the [four-plate example](../examples/busbar.json) from the project root.

```sh
python -m emlab busbar examples/busbar.json -o runs/busbar
```

List two to ten parallel plates in stack order. All have the same width and length. Supply one insulating gap between each adjacent pair. Conductivity defaults to 58 MS/m per plate. Choose a feed plate and the number of return plates tied at both ends. Each frequency is a separate sinusoidal case with the specified RMS current.

The model solves one-dimensional magnetic diffusion through each slab. The net current sets the jump in tangential magnetic field. The cumulative current below a plate divided by width gives its lower face field. The external field vanishes on both sides of the whole stack because loop currents balance. Even and odd current modes determine the complex power in each plate, including proximity loss in floating plates. Insulating gaps store magnetic energy.

Each column of the loop matrix drives one ampere through the feed and takes it back on the named return. `matrices.csv` contains resistance and inductance, with impedance equal to R + j 2 pi f L. In `summary.json`, `dc_ohm` gives the DC matrix in the same order. For each candidate subset, the solver enforces equal loop voltages and unit total return current. Complex current fractions follow the candidate's return order. The ranking minimizes maximum sampled RMS voltage drop. Charts show up to six candidates.

The model assumes wide flat plates, nonmagnetic media, ideal ties, negligible fringing and electrically short bars. Check joints, edge crowding, clearance, temperature and distributed effects separately. The ranking covers only the supplied geometry and frequencies.

[Regression checks](../tests/test_busbar.py) cover DC sheet resistance, low-frequency internal and external inductance, the skin-effect limit, reciprocity and symmetric current sharing.
