# Ring resonator hardware check

Run `python -m benchmarks.ring` from the repository root. The benchmark
downloads checksum-pinned KiCad artwork, production Gerbers and both
measured S2P files from the [published project](https://github.com/daskals/Substrate-Permittivity-Extraction-Using-Ring-Resonator/tree/487b3c79705e85d508b5cd9d95754eb3bea9f428).
Open `runs/ring/report.html` or inspect `comparison.csv` and `summary.json`.
The hardware files stay local. No measured peak enters the field solution.

## Geometry and scope

The [KiCad stack and artwork](https://github.com/daskals/Substrate-Permittivity-Extraction-Using-Ring-Resonator/blob/487b3c79705e85d508b5cd9d95754eb3bea9f428/Resonator_Design/Ring_Resonator_with_solder_mask.kicad_pcb)
specify a 1.51 mm FR-4 core, relative permittivity 4.5, loss tangent 0.02,
35 µm copper and 10 µm solder mask. The benchmark checks the top Gerber
for the 15.71 mm center radius and 3 mm aperture. This implies a 98.71 mm
path despite the project's 100 mm annotation. The feed outline extends
half its stroke width beyond the filled polygon. This gives a nominal
0.29 mm gap and 3.2 mm feed width.

Only the masked design is supplied. The bare comparison assumes the same
copper and core. These are CAD inputs, with no independent verification
of the finished geometry, frequency-dependent laminate properties, foil
roughness, mask Dk or connector launches.

## Interpreting the comparison

* The 3D model uses first-order tetrahedral edge elements, a perfect
  conductor ring and ground, and rotational phase constraints. One sector
  represents a full isolated ring. For each of the first three angular
  harmonics it searches near the guided-wave eigenvalue. These are
  frequency estimates. No driven connector response or loaded Q is solved.
* The domain has magnetic side and upper walls. Review both sector mesh
  refinement and domain padding. The substrate extends to the radial walls.
  The eigenproblem ignores dissipation. A separate 2D propagation estimate
  includes nominal dielectric loss and smooth copper.
* An optional loading estimate solves two local 3D electrostatic problems
  on the same mesh. The increment in trace capacitance from grounding the
  feed is applied at two opposite voltage maxima. The resulting
  transmission-line resonance condition assumes identical shunt capacitances.
  Actual feeds have finite impedance. This estimate omits feed radiation,
  connector parasitics and frequency-dependent coupling.
* The mask sweep uses assumed relative permittivities of 3, 3.5 and 4
  and a planar coating with filled gaps. Compare shifts with the isolated
  bare solution. The 3.5 scenario is illustrative.
* Measured peaks use local maxima in transmission above −40 dB with 5 dB
  prominence and at least 200 samples between peaks. The sample interval
  is about 3.74 MHz. Errors compare eigenfrequencies with measured loaded
  peaks and include both material uncertainty and model omissions.

Run `python -m pytest -q tests/test_ring.py` for the synthetic scaling,
mode, boundary, coating and loading checks.
