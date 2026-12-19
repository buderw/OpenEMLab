# Particle transport

Run `python -m emlab particle examples/particle.json -o runs/particle`. Set charge in coulombs, mass in kilograms and initial Cartesian position and velocity in SI units. Optional electric_V_m and magnetic_T vectors prescribe static fields. Inspect transient.csv or the line mesh trajectories.vtu in meters.

The nonrelativistic Boris update samples fields at the drift midpoint, applies electric half kicks around a magnetic rotation, then completes the drift. Use smaller steps until trajectories converge. The solver rejects magnetic rotations above 0.25 radians per step or speeds above 5% of light speed. Work is the discrete sum of sampled electric force dotted with displacement.

To replay OpenEMLab FDTD snapshots, set file to the exported fields.csv and supply start_s, dt_s and steps. The E component is along y and H along z. The replay assumes nonmagnetic media and reconstructs the magnetic half-cell and half-time-step staggering using the FDTD update interval dx/c. Linear interpolation adds these fields to any uniform background. Each midpoint must lie in the sampled domain of both fields. Snapshot decimation can dominate error. Check convergence by exporting additional frames.

No particle interactions, boundaries, radiation or collisions are modeled. The [checks](../tests/test_particle.py) cover uniform acceleration, cyclotron motion, energy conservation and FDTD handoff.
