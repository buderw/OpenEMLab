# OpenEMLab | Implementation proposal

Working name. Start with PCB and package signal integrity and power integrity. Keep the 3D geometry and solver interfaces usable for connectors, cavities, antennas and enclosures. The first release should answer two questions on the same design. How much voltage reaches the load, and how does a selected interconnect transmit and reflect a signal?

## Implementation checkpoint

Version 0.5 adds distributed plane extraction, explicit regulator networks, circuit and buffer screening, rank timing, statistical eyes, compact thermal and hydraulic models, one-dimensional wave propagation, and multiple design verification tools. The [current roadmap](docs/ROADMAP.md) tracks the 90% breadth goal separately from engineering validation.

Version 0.4 adds [multiport channel selection](docs/TOUCHSTONE.md), [fixture removal and automatic mesh checks](docs/CHANNEL_CHECKS.md), first-order routed roughness, [quantized DQ and DQS training](docs/TIMING.md), [capacitor selection](docs/PDN.md) and steady electrothermal feedback. The current straight coupon misses its reflection stability target. Improve domain boundaries and mesh convergence before treating small loss differences as design guidance.

Version 0.3 adds [routed full-wave experiments](docs/CUTOUT.md), impedance synthesis, complex S/Y/Z export, PDN target masks and [one-way copper heating](docs/THERMAL.md). See the [reviewed feature inventory](docs/catalog/README.md) and [next milestones](docs/ROADMAP.md). The following 0.2 notes and original sprint estimates are historical.

Version 0.2 adds [dielectric plies and roughness](docs/MATERIALS.md), [KiCad stackup import](docs/STACKUP.md), [tetrahedral copper DC](docs/SOLID.md) and a [layered RF coupon](docs/WAVE.md). The remaining geometry milestone is an arbitrary PCB cutout containing both dielectric and metal boundaries, calibrated ports, controlled outer boundaries and a converged full-wave solution.

The [study library](runs/index.html) and [README](README.md) describe the runnable preview. The first prototype uses a standalone Python core so we can test DC, differential networks and timing together. The framework comparison below remains open. No third-party workbench has been adopted. The current 3D solver is a narrow scikit-fem implementation. Palace, openEMS and PyPEEC integration remain future work.

| Workstream | Implemented | Next acceptance gate |
|---|---|---|
| DC and power | KiCad copper importer, sparse 2.5D sheet FEM, via barrels, probes, RLC impedance | Compare identical contacts with a separate solver and a four-wire coupon |
| Differential SI | 2D coupled FEM, cascades, four-port conversion, masks, TDR, cross-section viewer | Include routed bends and via discontinuities and compare against measured S4P |
| Timing | DQ/DQS geometry audit, periodic eyes, sampling adjustment and aggressors | Add independent read and write models, nonlinear I/O and device-specific thresholds |
| 3D | TEM verification and four-port PEC coupon | Converge transverse and longitudinal mesh independently and compare against another solver |
| Interface | Local workbench, CLI and offline reports | Improve stackup editing, geometry inspection and material libraries |

## Accelerated first week

Differential insertion and return loss share top priority with DC voltage drop. A week is the prototype target. Acceptance depends on the checks below. The longer estimates at the end cover qualification and generalization.

| Day | Deliverable | Acceptance |
|---|---|---|
| 1 | Headless CLI, board DC, uniform pair and four-port analysis | Solve synthetic cases and round-trip Touchstone with explicit polarity |
| 2 | Differential SI report | Plot Sdd21, Sdd12, Sdd11, Sdd22, conversion, group delay and limits. Recover known mismatch, delay and skew. |
| 3 | KiCad routing | Resolve selected straight pair geometry. Flag discontinuities, reference changes and unsupported features. |
| 4 | Timing and eye estimates | Apply measured or modeled transfer functions to data patterns, check bandwidth sensitivity and compare timing to pure delay |
| 5 | 3D full wave | Validate a guided wave with mesh refinement. Begin cutout and port integration. |
| 6 | DDR5 lane exploration | Evaluate DQ paths relative to differential DQS, both read and write, with per-bit skew, deskew and explicit setup/hold assumptions |
| 7 | Reproducibility | Archive inputs, versions, mesh and errors. Review numerical discrepancies before expanding coverage. |

### DDR5 qualification path

Use single-ended DQ and CA paths, differential DQS and CK, a defined launch and capture reference, and channel-specific loads. Separate read and write topologies. Model package and via discontinuities, rank loading, fly-by CA/CK, ODT states, aggressor patterns, driver and receiver IBIS models, voltage thresholds and jitter. Sweep Vref, sampling phase, training limits, PVT and manufacturing corners. Compare lane eyes, setup/hold margins and masks against the chosen device, controller and applicable JEDEC revision. Validate using measured channels and scope captures. Track command scheduling and refresh constraints separately from electrical timing. A linear matched-channel eye alone cannot certify a DDR5 interface.

## Decide what to reuse first

Run a short comparison before committing to a framework. Pin each candidate to a commit, record its license and dependencies, and run untrusted examples in isolated disposable environments with synthetic inputs. Keep the existing TI model folders outside this project.

| Candidate and upstream source | Trial | Decision |
|---|---|---|
| [SPIKE](https://github.com/wayri/SPIKE), Apache 2.0 for its own code with exceptions | Import a two-layer KiCad coupon, run DC headlessly, inspect its board representation and extension interface, reopen results | Adopt as a base if it preserves all required geometry and terminals, supports reproducible offline runs, and accepts external fields without a second board model. Otherwise use individual suitable modules or a separate workbench. |
| [KiPI](https://github.com/drewsum/KiPI) and [padne](https://github.com/atx/padne), GPLv3 | Compare the same DC loop, plated via and slotted plane with identical contacts and copper properties | Reuse a worker if it meets the tests and supports headless operation. Otherwise implement the sheet solver below. |
| [kicad2ems](https://github.com/lowprocess/kicad2ems), GPLv3+ | Exercise its KiCad cutout, low-frequency and openEMS workflows | Check for omitted copper, port changes and mesh limits before adopting any workflow. |
| [Palace](https://github.com/awslabs/palace), Apache 2.0 | Reproduce the upstream [CPW example](https://awslabs.github.io/palace/v0.16.0/examples/cpw/) and our coax sweep | Preferred 3D FEM engine for driven fields, electrostatics, magnetostatics and later eigenmodes. Requires an external volume mesh. |
| [PyPEEC](https://github.com/otvam/pypeec), MPL 2.0 option | Compare uniform DC and frequency-dependent loop impedance of a small via pair | 3D magnetoquasistatic RL extraction. Voxel resolution needs convergence checks. No dielectric or capacitive effects. |
| [openEMS](https://github.com/thliebig/openEMS), GPLv3 family | Run the [microstrip notch](https://docs.openems.de/en/latest/python/openEMS/Tutorials/MSL_NotchFilter.html) and match its geometry in Palace | Independent time-domain broadband check and optional radiation worker. |
| [scikit-rf](https://github.com/scikit-rf/scikit-rf), BSD 3-Clause | Round-trip complex S2P and S4P, renormalize, test mixed-mode conversion | Shared [network processing](https://scikit-rf.readthedocs.io/en/latest/api/generated/skrf.network.Network.html). |

These are upstream capabilities and proposed trials. Record measured errors, peak memory, elapsed time, setup steps and unsupported features for each trial. Do not score an unsupported case as a pass. Choose Apache 2.0 provisionally for original code. Review all third-party terms before copying, linking, bundling or publishing. No license has been applied yet.

## First implementation sprint

One lead and three subagents can work concurrently after freezing the first input and result examples. The first two acceptance datasets are in benchmarks/. Regenerate using python benchmarks/references.py. Only input goes to workers. Expected values stay in the test harness.

| Owner | Files owned | First deliverable and test |
|---|---|---|
| Lead | contracts/, cli/, tests/integration/ | Versioned JSON schema, command runner, backend inventory, result comparison and SPIKE decision record. Reject inconsistent units and missing return terminals. |
| Agent 1 | geometry/, fixtures/kicad/ | Generate a synthetic board with two strips, then a second with a via pair, a slot and an isolated island. Read back and verify layer count, copper area, hole positions and connected components. |
| Agent 2 | workers/dc/, tests/dc/ | Evaluate reuse and solve the strip case. Add an open-return failure and an unequal parallel path test. Return terminal voltages, branch currents and loss. |
| Agent 3 | workers/palace/, tests/wave/ | Pin a Linux build, reproduce CPW, generate tagged Gmsh coax, run both excitations and return complex network data. Start with a single frequency before sweeping. |

Integrate the analytic strip before moving the DC worker to imported geometry. A board with pads can have spreading resistance. Compare the exact strip to theory only with identical full-width contacts. Store a separate reference for the realistic pad geometry.

## Shared design

* Use a Python CLI and library for orchestration. Keep sparse and field calculations in compiled libraries. Profile before adding custom C++ kernels. Use Windows for the local interface and WSL2 or Docker Linux for heavy workers. This workstation has 12 logical processors and 64 GiB RAM. Start with one heavy job at a time, estimate mesh memory first and measure actual worker limits.
* A project holds versioned geometry, materials and studies. Preserve original IDs and source units. Use integer nanometres for planar geometry and SI in numerical interfaces. Include stack order, thickness, copper conductivity and temperature, complex dielectric data, pad stacks, plating, voids, nets, components and explicit terminal surfaces. Record overrides and their provenance.
* Follow the [KiCad board format](https://dev-docs.kicad.org/en/file-formats/sexpr-pcb/) and [zone fill specification](https://dev-docs.kicad.org/en/file-formats/sexpr-intro/). Read filled polygons, transforms, slots and drill spans. Flag missing fills and unknown plating. Never silently connect islands by net name. Later add IPC-2581, ODB++, Gerber plus drill and stackup mapping, then STEP solids with material and net assignment.
* Compile a separate mesh per study. Share geometry IDs across sheet triangles, cross sections, voxels, tetrahedra and FDTD grids. Preserve nearby conductors and return paths in cutouts. Increase the surrounding region until results stabilize. Expose the exact simulated geometry for visual inspection.
* Each job contains a manifest, backend version, input hash, mesh settings, convergence history, solver log and status. Return JSON summaries, HDF5 arrays, VTK fields, CSV terminal tables and Touchstone networks. Store ordered ports, signal and return, polarity, mode, reference planes, reference impedance, phasor convention and de-embedding distance. Follow the [Palace port guide](https://awslabs.github.io/palace/stable/guide/boundaries/) when comparing phase. Keep raw and processed data separate.
* Build a local desktop interface around the CLI. First show board layers, terminal selection, mesh preview, voltage and current probes and plots. Next add linked 3D fields, cross sections, Smith charts, run comparisons, cancellation and cached reruns. Keep every GUI study reproducible from the command line.

## Release sequence and proposed acceptance gates

These tolerances are starting targets for ideal fixtures. They do not state accuracy on customer boards. For each numerical case save three refinement levels and compare the final two, then check an independent reference.

1. **DC power delivery.** Solve sheet conduction with thickness-weighted conductivity and sparse FEM, tying layers through plated barrel resistances using actual annular area. Include source and return, distributed contacts, load current, optional contact resistance and power balance. The two 100 mm by 2 mm by 35 micrometre strips at 5 A should give 49.2571 milliohms total, 0.753714 V at the load from 1 V, and 1.23143 W dissipated. Require under 0.5% resistance error and relative current and energy imbalance below 1e-6. Flag floating loads. Report area-averaged current density near corners since point peaks may diverge.
2. **2D quasi-TEM lines.** Solve electrostatics once per excited conductor and repeat in vacuum for the external inductance matrix with nonmagnetic materials. Add dielectric loss and frequency-dependent conductor loss separately. Return multiconductor RLGC per metre, impedance, delay, odd/even modes and cascaded networks. Match coax L and C within 1%. Then compare stripline and coupled microstrip against an independent solver. Document the uniform-section assumption.
3. **3D full wave.** Promote the parallel Palace prototype to a cutout workflow. For the supplied vacuum coax sweep require both reflection magnitudes below 0.02, transmission magnitude within 0.1 dB of unity, and phase error within 2 degrees at the end planes. Compare complex values to avoid wrapping errors. Check both directions, reciprocity and passivity. Next run a four-port differential pair and via transition. Compare against openEMS with aligned boundaries, materials and ports.
4. **3D quasi-static and AC PDN.** Combine port-consistent RL extraction with electrostatic C and a circuit network for VRM impedance, capacitors, mounting parasitics and loads. Avoid counting shared parasitics twice. Verify the low-frequency resistance limit, analytic RLC resonance, transfer impedance and overlap with full wave over a documented frequency range. Export Z, Y, S and validated passive reduced models for SPICE.
5. **Electrothermal and system analysis.** Feed Joule heating into a thermal solve and iterate resistivity with temperature. Verify a known thermal resistance and heat balance. Add ngspice circuit coupling, then TDR, crosstalk and eye analysis with explicit bandwidth and termination assumptions. Check model compatibility and permissions separately for vendor models.
6. **Scale and qualify.** Add adaptive sweeps, remote Linux workers, partitioned boards, packaging and automated regressions. Manufacture a coupon with Kelvin taps, transmission lines and via transitions. Compare four-wire DC and calibrated, de-embedded VNA data to predictions using measured stackup and uncertainty. Publish validity ranges and failures by solver and geometry.

## Planning estimate

Allow 1–2 weeks for evaluation and reproducible examples, 4–8 further weeks for a narrow KiCad DC alpha, and roughly 3–6 months total for an integrated research preview with selected 2D and 3D cases. These are planning estimates assuming sustained engineering and EM review. Re-estimate after the first mesh and importer tests. Broad commercial-grade coverage, robust arbitrary CAD and measured validation are a multi-year effort.
