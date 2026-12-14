# Distributed plane impedance

Run `python -m emlab planes examples/planes.json -o runs/planes` from the repository root. The example uses two actual filled polygon layers on a synthetic KiCad coupon. Select one power net and a different return net on adjacent layers. Use a single connected intersection of the two conductors. The mesh follows that intersection. The input requires foil thicknesses and constant dielectric properties for every ply in between. This study excludes vias and arbitrary attached routing.

The scalar voltage approximation assumes fields confined between closely spaced planes. It neglects edge fringing, skin effect and radiation. For dielectric spacing h, loop inductance per square is μ₀h. The two DC sheet resistances add. The effective complex permittivity is the series combination of the plies. Capacitance per area is ε/h.

Linear XY triangles supply the stiffness K and lumped nodal areas. At angular frequency ω the solver adds K/(R + jωL) to the diagonal displacement admittance and any contact shunts. Port nodes inside each radius receive area-weighted current. The same weights average voltage. Port and shunt centers must lie within the overlap. Check the mesh resolves each footprint. Series shunt R, L and optional C values include any mounting parasitics.

The lossless, bare-plane eigenproblem excludes the constant mode, damping and mounted components. Impedance sweeps include them. Sweep ports are driven separately with 1 A while other ports remain open. For the spatial map only, `current_A` and `phase_deg` specify simultaneous port excitations, defaulting to 1 A at the first port. The nearest frequency to `field_hz` is used, defaulting to the lowest bare resonance.

* `sweep.csv` contains the complex Z matrix. A finite sweep can miss high-Q peaks.
* `plane.vtu` includes normalized modal shapes, complex nodal voltage and sheet current in A/m. XY coordinates are in millimetres. The report displays triangle averages.
* The mesh is limited to 1,400 nodes for the dense eigenproblem. Refine pitch and frequency separately.

For the 80 × 50 mm, 0.15 mm separation, Dk 4.2 fixture, the computed capacitance is 991.67 pF and the first bare resonance is 913.72 MHz. [Tests](../tests/test_planes.py) compare the first six modes with the rectangular cavity formula, check reciprocity and check the low-frequency capacitive limit. No physical board measurement has been performed.
