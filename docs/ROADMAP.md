# What to build next

[Feature comparison](catalog/README.md) · [Search the matrix](catalog/coverage.html) · [Download the data](catalog/coverage.csv)

The 0.9.0 preview covers 209 reviewed tasks in a tested scope and 253 partially. Three tasks have no implementation. Current breadth is 462 of 465 tasks (99.4%). Reaching 90% in tested scope requires 210 further tested tasks. A task count treats a chart and a field solver equally. The sequence below instead prioritizes confidence in differential insertion loss, return loss, DDR timing and power delivery. IDs point to the reviewed rows in the matrix.

## Remaining gaps and verification

* A127 requires a profile-specific Ethernet COM implementation and comparison with reference vectors. The current statistical margin screen uses user-defined limits.
* C46 requires a documented Celsius CIM exchange path and round-trip fixtures.
* A134 requires documented functional-safety tool qualification. Fault studies and unit tests cannot provide that qualification.

The priority for partial workflows is independent validation, especially measured channel correlation, package and launch convergence, and round trips with vendor tools. Review [adapter guides](../README.md#pcb-extraction-and-validation) before relying on any optional integrations. Offline test doubles establish the call sequence and data conversions only.

## Current priorities

The product goal spans electromagnetic, signal and power integrity,
thermal, and system analysis. Use one physical board and keep numerical
checks separate from measurement correlation. Run the shared examples
before widening the supported geometry.

| Area | Working baseline | Next implementation and acceptance check |
|---|---|---|
| Board interchange | [IPC materials and mixed via clearances](IPC.md), [connectivity groups](LAYOUT.md), planar ODB++ | Extend [negative planes](IPC.md) to mixed pad flashes and thermals. Compare island counts, void areas and drill spans with source fixtures. |
| Signal integrity and RF | [Hybrid planning](HYBRID.md), [port convergence](PORTSTUDY.md), [channel correlation](CORRELATION.md) | Repeat anchored convergence checks on measured via coupons with known reference planes. Resolve the [backplane holdout](FIELD_HOLDOUT.md) phase and upper-band loss discrepancies. |
| Power integrity | [3D copper current and voltage](SOLID.md), [plane analysis](PLANES.md) | Link package and VRM terminals to the physical copper groups. Verify DC resistance and low-frequency impedance against the same source and load definitions. |
| Thermal and reliability | [Board conduction and component heat](THERMAL.md), [cooling](COOLING.md) | Validate compact junctions and spatial cooling against hardware. Extend to nonuniform sink temperatures and resolved package geometry. |
| Timing and memory | [Device models](BUFFERS.md), [rank timing](MEMORY.md) | Connect package and channel networks to the buffer model. Test DDR turnaround, switching noise and protocol-aware timing. |
| Measurement and automation | [Coupon inventory](COUPONS.md), [channel comparisons](CHANNEL_CHECKS.md) | Add independent board and package holdouts. Record stack, port order, reference planes and material provenance with each regression. |

Preserve the reviewed denominator. Require a runnable workflow, documented
scope and regression evidence before changing a gap to tested. Track external
validation separately.

## Implemented foundations

The [channel checks](CHANNEL_CHECKS.md) now compare matched-grid networks, remove characterized fixtures, test mesh sensitivity and refine XY pitch. [Routed loss](CUTOUT.md) uses a first-order perturbation. Continue with independently characterized launches and more accurate geometry. [Touchstone](TOUCHSTONE.md) supports multiport selection and version 2 export.

[Timing](TIMING.md) now includes bounded strobe and per-bit tap selection. [Thermal feedback](THERMAL.md) iterates spatial copper temperatures and resistivity under steady load. [Decoupling](PDN.md) searches discrete populations with explicit mounting parasitics. The remaining work below extends these models and establishes external validation.

## 1. Qualify the differential channel

**First gate — PCB cutouts and calibrated ports.** H75, H76, H91, H97, A46, A47, A55.

* Build equal-length through, bend, via, and two-line calibration coupons with matching launch planes and identical stacks. Use each coupon for both automated full-wave runs and measured S4P comparison. Include positive/negative reversal and unexpected ground breaks as deliberate failures.
* Refine the trace edges, anti-pad and barrel locally. Refine XY, height and outer domain independently. Track complex S, phase, group delay, mode conversion, mesh size, memory and runtime. The present [transition](CUTOUT.md) shifts 0.58 dB in return loss between two grids. Numerical residuals alone cannot close this gate.
* Add numerical mode ports, a validated matched calibration fixture and a TRL workflow. Add absorbing boundaries. Transfer the finite-conductivity and roughness models from the uniform solver onto both sides of real routed traces. Fit dielectric data only from independent material measurements.
* Proposed initial regression targets over the chosen band are a change below 0.1 dB in insertion loss and 0.01 in absolute complex reflection between the two finest sweeps, with less than 2° transmitted phase change away from nulls. Confirm the targets against an independent solver and VNA uncertainty before making a hardware accuracy claim.

**Second gate — complete channel networks.** H72, H74, H79, H80, H83, A83, A88.

Extend multiport termination choices, add automatic cutout generation, cached reusable discontinuities, line and 3D model stitching, and validated passivity and causality checks. Use impedance normalization and polarity records at every interface. Test a stitched channel against a monolithic reference and a measured differential channel.

## 2. Move from timing experiments to DDR5 verification

H48, H49, H52–H63, A101–A110, A115–A117, A128.

1. Map DQ, DQS, CK and CA paths to devices, byte lanes and ranks. Include package delays, stubs, adjacent aggressors and power returns. Flag every ambiguous connection.
2. Load controller and DRAM IBIS models, receiver thresholds and applicable timing specifications. Separate read, write and turnaround states. Model dynamic termination, simultaneous switching and Vref.
3. Validate training against device-specific tap ranges and add DQS duty-cycle distortion, pattern dependencies, equalization, PVT corners, jitter and eye masks. Verify a known failing lane and its corrected design. Add command and address timing and protocol scheduling as a separate check.
4. Correlate known board captures and compare at the same electrical reference planes. Require traceable device, model and standard revisions before labeling a result compliant.

## 3. Extract distributed power and close the thermal loop

H116, H118, H127–H133, A148, A151, A154, C54, C55, C58, C59, C73.

* Add multi-rail DC source sharing, remote sense, via ratings and load limits. Compare voltage, current sharing and heat against Kelvin measurements on a known stack.
* Derive AC plane and via models directly from layout. Validate driving and transfer impedance against a two-port measurement. Extract mounting inductance from geometry, add bias-dependent capacitor data and optimize physical placement. Recheck designs against impedance, cost and area constraints.
* Extend [copper conduction](THERMAL.md) into the laminate, packages and thermal interfaces. Extend spatial feedback into transient loads and include contact heating. Validate energy conservation, measured transient response and steady temperatures independently.
* Add electronics airflow, radiation, fans and cooling assemblies only after the conduction and source mapping are validated. Use an external CFD solver initially. Keep domain-specific meshing and validity checks visible.

## 4. Expand usability and scale

C28–C38, H14–H20, H24, H32–H36, H105, H106, H113, P9, P22, P30.

Extend the [layout explorer](LAYOUT.md), [IPC-2581C](IPC.md), [Allegro](ALLEGRO.md) and [ODB++](ODB.md) adapters using production exports and independent connectivity and copper-area checks. Add a shared stackup and material library, named studies and revisions, cross-probing, rule checks and replayable parameter sweeps. Then add worker queues, memory estimates, cancellation, checkpoints and remote execution with result provenance. Keep optional vendor bridges separate from the open solver core.

## Deferred specializations

Antenna arrays, wireless propagation, filter synthesis, motors, chip signoff, crash and lifetime prediction are separate product tracks. Revisit them if an actual board workflow depends on them. The [broader index](catalog/portfolio.md) records portfolios outside this comparison. No license or interoperability rights are assumed.
