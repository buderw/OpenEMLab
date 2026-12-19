# Field, power and receiver studies

From the repository root, activate the project environment and run `python -m emlab.demo` for the full offline library. The following synthetic studies also run independently.

```powershell
python -m emlab cavity examples/cavity.json -o runs/cavity
python -m emlab wave examples/shunt.json -o runs/shunt
python -m emlab ipc examples/antipads.json -o runs/antipads
python -m emlab planes examples/broadplane.json -o runs/broadplane
python -m emlab interposer examples/interposer.json -o runs/interposer
python -m emlab statistical examples/statistical.json -o runs/statistical
python -m emlab serial examples/serialrx.json -o runs/serialrx
python -m emlab duct examples/duct.json -o runs/duct
```

Each folder includes an HTML report, JSON summary and manifest. Results below describe numerical models and synthetic verification cases. No measurements were used to tune them.

## Electromagnetic fields

The **cavity** solver uses first-order tetrahedral edge elements in a rectangular perfectly conducting enclosure. A constraint on gradients of interior nodal functions removes electrostatic null modes. The solver reports residuals of the original curl-curl equation. In a uniform box it also compares the ordered frequencies with the analytic spectrum, including repeated modes. Near degeneracy, compare the mode subspace because individual field orientations can rotate.

Specify box dimensions in mm and divisions on each axis. Optional `inserts` have `bounds_mm` as two opposite corners, `er` and optional `mu_r`. Align boundaries with cell faces. Material constants are real, scalar and frequency independent. Open `modes.vtu` in a field viewer for individually normalized electric and magnetic shapes. The energy profile uses cell-average electric fields. Repeat on a finer grid to assess discretization error.

The **wave** fixture accepts an optional `shunt` at an interior z mesh plane. Its parallel elements use ohms, henries and farads. The sheet spans the guide cross section, and the admittance is normalized to the TEM line impedance. The report compares transmission, both reflections and dissipation to a uniform-line solution. Absorbed power is integrated from the tangential sheet field. A lumped component placed between arbitrary board pads would require a different field coupling.

The [IPC adapter](IPC.md) accepts an explicit centered circular ANTIPAD in place of a missing inner via land. It applies the clearance only to filled contours. The [four-layer XML](../examples/antipads.xml) uses the pad-use distinction in the [IPC-2581C padstack description](https://www.artwork.com/ipc2581/IPC-2581C.pdf#page=176). Verify the imported voids and split nets before a field solve. Sheet DC joins successive retained lands over the actual barrel distance. Solid conduction still requires all lands.

## Broadband power delivery

The **planes** study works on the connected overlap of two adjacent pours. Use a circular contact or set `pin` to a power-layer SMD pin such as `U1.1`. A pin uses the covered mesh nodes and the opposite plane as its reference. Refine until the contact covers enough nodes and the impedance is stable.

* Enable `skin_effect` for one-sided slab impedance on each conductor. The back surface is assumed to have zero tangential magnetic field. An optional `foil_stack` lists conducting plies from the facing dielectric outward. Supply `thickness_um` and `rho_ohm_m` for each. Their thicknesses must sum to that board layer's copper thickness. A per-plane `roughness` model adds surface excess impedance using the facing conductor's resistivity.
* An optional shunt `mount` adds an isolated two-cylinder external loop inductance from `via_xy_mm`, `outer_diameter_mm` and `length_mm`. Alternatively supply a separate mounting layout in `board`, two ordered via identifiers in `vias` and `plating_mm`. The [assembly example](../examples/interposer.json) reads the centers, drill and span from a synthetic two-via layout. Match net names to the selected planes. Keep this contribution out of the part ESL. Reference-plane proximity, parallel returns and end fields can change the result.
* Enable `spreading_map` to evaluate resistance and external inductance from the first contact to a point sink on each mesh node. These bare maps omit shunts, skin effect and fringing. Inspect `plane.vtu` and compare identical meshes. Point-contact extrema depend on local discretization.

The **interposer** study joins multiport plane and lumped PDN blocks on a common frequency grid. Each port represents a supply-to-return voltage. Use `Block.Port` labels and total loop impedances for links. A missing destination connects the branch to the ideal differential reference. Fields are solved separately for each block. There is no full 3D coupling between blocks.

The optimizer reuses the open terminal matrices for every legal capacitor population. It eliminates branch currents at each frequency, including all mutual terminal impedances. `populations.csv` lists the sampled worst ratio and cost. When no candidate passes, the report selects the lowest ratio and flags the failure. Repeat with denser frequency samples near resonances. `sweep.csv` contains the final complex impedance matrix in port order. `connections.svg` shows equivalent external branches and their current magnitudes at the worst sampled drive frequency.

## Receiver estimates

The **statistical** study uses raw per-lane Gbit/s. PAM4 carries two bits per symbol. A one-symbol pulse is isolated by subtracting an all-low response and normalizing the voltage swing. TX FIR coefficients are ordered from earliest precursor to latest postcursor and have a unit absolute-sum budget. The optional CTLE uses one zero and two poles in Hz with unit DC gain.

At each phase the ideal decision feedback equalizer cancels the requested nominal postcursors assuming correct prior decisions. The estimator enumerates the largest interfering symbols and folds residual variance into Gaussian noise. `noise_rms` uses normalized levels after equalization, with outer levels at ±1. Sampling jitter uses Gaussian quadrature. Gray PAM4 error probability includes crossings over multiple thresholds. The reported best phase is optimized on the same channel. Vary exact tap count and verify channel bandwidth and time-window adequacy. The graph floors BER at 1e-30 and very small estimates can underflow. The calculation excludes error propagation, clock recovery and vendor AMI execution.

The **serial** study can include a `receiver` object. It inherits each lane's port order, reference, line rate and modulation, and runs a forward differential receiver study. The bidirectional project masks remain separate from the receiver estimate. In the example one lane fails a project mask. A low estimated BER does not override that finding.

## Volumetric cooling

The **duct** study uses a uniform hexahedral grid, staggered velocities and cell pressures. Specify integer block bounds with inclusive lower and exclusive upper indices. The x faces are pressure openings. Solid and external side walls impose no slip. A linear series duct resistance in Pa per cubic metre per second shares the available pressure with the solved volume.

The momentum equation assumes creeping flow. Inspect Reynolds number before relying on the result. Inertia, buoyancy and turbulence are omitted. Use the shallow [airflow model](BOARD_SYSTEMS.md) for a separate buoyancy screen. Heat transport uses harmonic conduction through fluid and solid cells, upwind enthalpy, ambient inflow and insulated exterior surfaces. Cell sizes limit resolution of narrow gaps.

For a transient, assign solid volumetric heat capacities in J/(m³ K), time step in seconds and stages with component powers in watts. Each stage overrides the base powers for the names supplied. The initial temperature is uniform at inlet temperature. The solver uses backward Euler with fixed flow and reports heat input, stored energy, exhaust energy and imbalance. Check smaller time steps and finer cells. `flow.vtu` stores the steady base-power solution, with pressure meaningful only inside fluid cells.
