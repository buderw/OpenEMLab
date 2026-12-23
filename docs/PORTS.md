# Cutout feeds, transverse boundaries and hybrid routes

These options apply to the local Maxwell solver and to cutout sections inside
an eight-pair study. Treat this as experimental extraction. Compare a uniform
line, inspect the mesh and move the window boundaries before interpreting a
transition. Passing a residual or reciprocity check does not validate a port.

## Reproduce the straight control

```powershell
python -m emlab cutout examples/port_control.json -o runs/port_control
python -m benchmarks.ports
```

The [fixture](../examples/port_control.kicad_pcb) uses the transition
example's outline with straight internal traces, two reference planes and
one homogeneous lossless dielectric. The benchmark compares complex Sdd11
and Sdd21 against a separately discretized [cross-section solve](PAIR.md).
The two models share a nominal geometry with sheet conductors. The 2D
model assumes an effectively infinite lateral domain. The 3D study has
finite transverse boundaries and a discrete longitudinal mesh.

Open `runs/port_benchmark/report.html` to compare the curves. The same
fine mesh is used for each feed choice. A fourth study coarsens the mesh
to expose sensitivity to through-ply and transverse resolution. The plots
use signed scattering magnitudes and absolute complex differences. The
model is synthetic. No external extraction is required.

## Feed selection

In each window, the signal layer comes first in `near_layers` and
`far_layers`, followed by one or two adjacent reference layers. All
signals must cross the end face on one common layer. Each return plane
must cover every crossing and continue through the window. The common
terminal convention can represent two continuous enclosing planes without
a geometric short between them inside the computational window. Inspect
`ports` to confirm which layers were used.

| port_mode | Behavior |
|---|---|
| `auto` (default) | Detect a second adjacent return with the same net, including when only one was named. Use the static profile for two returns and the original width-averaged feed for one. |
| `single` | Use exactly one adjacent return. Specify it explicitly for ambiguous stripline ports. |
| `split` | Combine the two signed voltage integrals with normalized inverse-distance weights. This is a geometric approximation. |
| `wave` | Solve [vector waveguide modes](VECTOR_PORTS.md) at each sampled frequency and project onto the selected terminals. |
| `quasi_tem` | Solve transverse electrostatics at each end. Use the terminal profiles for both excitation and observation. |

The static solve uses the actual triangular end face. Each selected signal
has a unit-potential excitation while the other conductors are held at
zero. A nodal potential difference gives the oriented edge field E. For
the permittivity-weighted tangential mass matrix B, the current profiles
are G = B E (Eᵀ B E)⁻¹. This gives Eᵀ G = I. The port capacitance rows
record the corresponding electrostatic energy matrix in F/m. Material
properties at the ports use nominal Dk. The interior retains frequency
dependence. The formulation omits higher-order modal loads, radiation
through the end planes and eigenmode tracking. No calibration of a
physical launch is implied.

### Experimental terminal impedance refinement

Run `python -m emlab cutout examples/port_refined.json -o runs/port_refined`.
With quasi-TEM feeds at both ends, `port_refinements` selects zero (default)
through three subdivisions. Each step splits every end triangle into four,
up to 60,000 triangles per end. The first port entry at each end stores
`port_refinement` with the raw and refined capacitance and impedance
matrices, triangle counts and current transform. The original
`port_capacitance_F_per_m` remains the volume mesh estimate.

Each level solves the transverse problem with nominal dielectric and again
in vacuum. The external inductance is L = μ₀ ε₀ Cvac⁻¹. The symmetric
positive impedance solves Z C Z = L. The solver inserts an ideal reciprocal
transformer T satisfying Tᵀ Zraw T = Zrefined by replacing G with G T
in both the excitation and observation operators. This changes the terminal
definition and can mix coupled conductors. It leaves the interior fields'
discretization, propagation error and missing higher modes unresolved.

The benchmark includes this option alongside unscaled runs. Check both
complex transmission and reflection against independent volume refinement.
Use extra care for asymmetric or dispersive channels and discontinuities.
No measured S-parameters enter the transform.

### Boundary and geometry choices

* [Unstructured tetrahedra](LOCAL_MESH.md) allow depth-limited refinement of sheet models.
* `sidewalls` defaults to `pmc`. Choose `radiation` to add an outgoing
  first-order term to the transverse exterior faces. For exp(+jωt) the
  curl-curl matrix receives +j k₀ √εᵣ times the tangential face mass
  in each adjacent material. This is a local approximation. It can absorb
  guided energy in a narrow window and reflect oblique incidence. There
  is no PML. Vary clearance and compare the two settings.
* `edge_refinement_mm` lists positive distances from signal edges on
  either port. The mesher inserts transverse constraints at those offsets
  on both sides of each edge. Use `ply_grading: "cosine"` with multiple
  `cells_per_ply` to cluster cells near interfaces. XY refinement still
  extends throughout the retained stack.
* `finite_foil: true` extrudes rectangular PEC foil solids with thickness
  from the board. Supply `foil_fill` keyed by retained internal copper
  layers, e.g. `{"In1.Cu":{"er":4.1,"tan_delta":0}}`. Exterior gaps
  default to air. Dielectric ply thicknesses refer to the space between
  foil faces. The solver eliminates all edges in the metal volumes and
  labels these cells with material ID −1. This models geometric thickness
  and sidewall capacitance. Use [first-order loss](FOIL_LOSS.md) for rough
  faces and edges. Backdrills still require sheet geometry.
* [Per-layer lands and drilling](PADSTACKS.md) affect the actual
  geometry. The optional enlarged backdrill is an air volume. A residual
  wall runs from the stop layer to a separate mesh plane at the specified
  stub length. Inspect `via_geometry` and the VTU material tags.
* [Stack reduction](SHIELD.md) drops exterior plies only behind verified
  continuous metal. A perforated reference or through drill can prevent
  reduction entirely.

### Sparse solution and sampling

An augmented sparse system couples terminal currents to the field. The
default `factorization: "auto"` attempts SuperLU with symmetric ordering
and diagonal pivot preference. It retries with ordinary partial pivoting
on factorization failure, excessive residual, reciprocity error or a
passivity violation before the optional loss correction. See
`pivot_fallback_indices`. Set `factorization: "pivoted"` for a direct
cross-check. Low-frequency ill-conditioning and resonances may remain.
Compare complex responses using both settings for critical studies.

Set `factorization: "recycled"` to [reuse a field basis](ADAPTIVE.md#reusing-field-solutions)
with a full residual check at each solved frequency.

For CPU sweeps, `frequency_workers` can run one to eight independent
factorizations concurrently. More workers increase peak memory. Default
is one. For fewer direct solves use [adaptive sampling](ADAPTIVE.md).
This includes large extruded meshes and first-order conductor loss. Each worker
needs memory for its own factorization. Keep a single worker for CUDA,
field recycling and adaptive mesh refinement. Always check narrow resonances
and weak coupling with independent direct solves.

## Hybrid eight-pair route

```powershell
python -m emlab osfp examples/hybrid.json -o runs/hybrid
```

The [hybrid input](../examples/hybrid.json) uses the existing synthetic
via bank. The outer `bounds_mm` specifies the total physical channel
between terminal planes. The planner clusters selected signal drills
using `via_margin_mm`. Overlapping X windows merge. Alternatively set
`windows_mm` to ordered [left, right] intervals for discontinuities that
need explicit placement. Every window uses the common Y bounds. Choose
the window clearance to include the local return geometry and allow
evanescent fields to decay. Vary the boundaries to check sensitivity.

The remaining X intervals must contain uniform parallel rectangular
copper, aligned in physical P/N order on one layer per interval, with
continuous adjacent returns. The planner rejects nonuniform remainders.
Put cross-section settings under `line` and full-wave settings under
`window`. Review both conductor models independently. Default PEC windows
omit conductor loss while uniform sections include their normal copper
model. Multiple 3D windows share a common frequency sweep. Only the first
writes a field VTU. Each section's metadata and port settings are in the
summary. The cascade retains all single-ended S coefficients. It assumes
matched terminal definitions and omits nonlocal coupling across sections.

This is a restricted common-bank workflow. It cannot automatically divide
individually meandering lanes, arbitrary branching nets or pin fields.
Use separate characterized multiport data for unsupported sections.
