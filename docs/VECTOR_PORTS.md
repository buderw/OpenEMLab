# Vector modes on routed ports

Run the following commands from the repository root.

```powershell
python -m emlab cutout examples/wave_port.json -o runs/wave_port
python -m emlab osfp examples/hybrid_wave.json -o runs/hybrid_wave
```

Select `port_mode: "wave"` on a cutout or inside a hybrid window. The
solver computes vector waveguide eigenfields on the actual end triangles at
each directly evaluated frequency. The setting is experimental. Use it to
study the effect of transverse field shape on single-ended terminal data
and derived differential S-parameters. Compare against `quasi_tem` and a
finer volume mesh with the same reference planes.

## What the solver computes

The mixed formulation uses first-order Nédélec transverse edges and nodal
longitudinal fields. Let D denote the oriented gradient, C the transverse
curl energy, M the unweighted edge mass, Mε the dielectric edge mass and
Nε the dielectric nodal mass. For λ = β²/k₀² the unknowns satisfy

```
(Mε − C/k₀²) E + M D w = λ M E
Dᵀ Mε E + k₀² Nε w = 0
```

The sign of w follows the incidence convention. PEC edges and PEC scalar
nodes are eliminated. A shifted sparse solve targets the propagating
modes. Each magnetic trace is proportional to √λ M (E − D w/λ).
The solver projects the electrostatic terminal fields onto the propagating
electric subspace, combines the corresponding magnetic traces and
normalizes them against the original terminal fields. Using the same real
profile for loading and observation preserves reciprocal coupling.
[Terminal scaling](PORTS.md) remains optional.

At each end the first entry in `ports` contains `wave_modes`. Review the
effective indices β/k₀, relative residual and per-terminal projection error
at every evaluated frequency. The latter is the relative transverse
electric field difference in the unweighted mass norm. Smaller values
indicate better overlap with the static terminal definition. The report
plots indices by descending rank when the count is constant. Ranks can
exchange at crossings. Adaptive sweeps report modes only at solved points.

## Limits and controls

* The eigenproblem uses the real part of the dispersive permittivity,
  magnetic outer walls and ideal conductors. The volume solve can retain
  dielectric loss, radiation walls and first-order metal loss.
* The network retains one load per selected terminal at the specified
  reference impedance. Additional propagating modes have no independent
  matched loads. Evanescent modes are omitted. Leave straight clearance
  between discontinuities and ports and repeat with displaced windows.
* Rectangular parallel-plate controls exchange the wide dimension to
  exercise TE and TM cutoff. Tests check the mode count below and above
  cutoff and the second index against √(1 − (fcutoff/f)²) in vacuum.
* A homogeneous synthetic stripline with two conductors and separate
  return planes supports a degenerate TEM subspace. Tests check the index
  against √εᵣ and compare complex scattering with electrostatic profiles.
  The coupled microstrip test checks distinct dispersive modes, power and
  reciprocity. These tests do not establish accuracy on production launches.
* A failed eigenpair residual, missing modes or weak overlap stops extraction.
  Check reference continuity, end-face resolution, cutoff and window size.
