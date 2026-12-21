# Routed LPDDR5 read-strobe benchmark

This is a numerical sensitivity check on the [Antmicro LPDDR5 testbed](https://github.com/antmicro/lpddr5-testbed/tree/cea331b8c5e3f1c47fce71aa02077f7295c96107).
The source layout is Apache-2.0 licensed and fetched separately. Use the pinned revision.
The benchmark script checks its digest and compares the reconstructed window against
the clipped copper on each layer before meshing. The generated PCB files are solver
inputs only. They contain filled copper and drill geometry with no fabrication metadata.

## Reproduce

From the repository root with the Python environment active, run the following commands.
Use a fresh output folder. The default check requires [CUDA](CUDA.md).
Pass `--backend cpu` for CPU or `--backend auto` to allow CPU fallback.
The largest factorizations can take substantial memory and time.

```sh
git clone https://github.com/antmicro/lpddr5-testbed.git runs/lp5src
git -C runs/lp5src checkout cea331b8c5e3f1c47fce71aa02077f7295c96107
python -m benchmarks.lpddr5_window runs/lp5src/lpddr5-testbed.kicad_pcb --all
python -m benchmarks.lpddr5_check
```

Open `runs/lp5/sensitivity.html`. The JSON alongside it records worst differences
in dB and absolute complex S over 11 samples from 3 to 8 GHz. Use
`--reuse-cutouts` with the same backend to redo the cascades from prior solves.
This checks input hashes and settings. Rerun without that flag after solver changes.

## Screen the entire board in one command

With the same checkout, run the following from the project root.

```sh
python -m benchmarks.lpddr5_bus runs/lp5src/lpddr5-testbed.kicad_pcb
```

This board-specific study reads both channels and reset from KiCad.
It identifies 75 conductors and 186 package and edge contacts.
Separate inputs and additional monitor taps can give a conductor three
ports. Read `runs/lp5bus/ports.csv` before assigning sources and loads.
Every port has a 50 ohm single-ended reference. Port numbers are one-based,
grouped by signal with U1 first. The length column is the sum over all
modeled trace branches for the signal, repeated for each of its contacts.

The script derives per-layer propagation from isolated cross-section
solves, reuses those solutions across widths and frequencies, stamps
transmission-line admittances and applies nominal series and shunt
resistors. It uses the layout's DNP flags. Pads and vias are ideal nodes.
Copper arcs retain their centerline lengths. The model assumes adjacent
continuous reference planes. It omits return discontinuities, launches,
bend effects, self-coupling of meanders and inter-signal coupling.
The branch solver checks connectivity, reciprocity and sampled passivity.

The resulting `screen.s186p` is block diagonal. Cross-signal zeros mean
coupling was omitted. Do not use those zeros to evaluate crosstalk.
The separate 3D studies below examine a smaller part of the same board.
The [measured meander study](MEANDERS.md) uses a different board.

## Scope

The four single-ended ports follow channel B RDQS0 from board Y 86.22 to
93.75 mm. The near and far ends are on B.Cu. The middle trace runs on F.Cu
from 87.78 to 91.20 mm. Each end of that trace has two signal vias and two
ground vias. The original board coordinates are rotated so the solver drives
along positive X. All six copper layers are retained. Unported neighboring
nets are clipped at the window. Solder mask, finite copper, conductor loss,
roughness, connector, package and the rest of the route are omitted.

| Result directory | Calculation |
| --- | --- |
| joined3d | Entire 7.53 mm span in a single 3D mesh |
| split | Three cascaded 3D sections with the same nominal resolution as joined3d |
| matched | Same two outer sections with a uniform quasi-TEM middle trace |
| split80, split60 | Three 3D sections at finer resolutions |
| b1, bw | Width sensitivity for the first transition |
| step60, step45, step40 | Vertical resolution checks for the first transition |

Every directory contains a report and a physical `channel.s4p`. The first two
ports are near P/N and the last two are far P/N, with 50 ohms per port.
The ideal connections in the cascades omit fields coupling across separate windows.
The single-volume and split windows also have different lateral extents.
Examine complex reflection alongside dB near minima. Agreement between these
models alone cannot establish accuracy against hardware.

## Check the 2D to 3D connections

After preparing all five windows, run
`python -m benchmarks.lpddr5_check --interfaces` to add the port comparison.
Open `runs/lp5/interfaces.html` for signed transmission, reflection and phase.
The companion JSON includes maximum magnitude, complex and wrapped phase
differences across the sampled band. Phase at reflection minima can be unstable.

The experiment holds both via windows fixed within each comparison and
changes the middle section. The all-3D result cascades three separate volumes.
It does not use the single-volume solve. The 2D middle section uses the
published cross section and an ideal sheet conductor. The separate 3D
control uses an anchored grid and a continuous reference plane to exclude
shielded layers. A half-length control checks sensitivity to length.
No impedance targets or measured S-parameters enter the port correction.

The original comparison uses a 0.35 mm planar edge limit and single return
feeds. The two alternatives use quasi-TEM profiles, five transverse
refinements around conductor edges and 75 or 100 µm end regions with
0.45 or 0.42 mm planar limits respectively. All three use the same 60 µm
maximum dielectric step. Several settings vary together. The results
measure how well the two models agree for each setup and do not isolate
the effect of a single control. Check phase and reflection separately
before using either model for timing.

In the initial 11-point CUDA run, the largest SDD21 magnitude differences
between the three-volume and hybrid calculations were 0.786 dB for the
original setup and 0.050 and 0.080 dB for the two alternatives. Maximum
phase differences were 1.45°, 2.66° and 2.10° respectively. The alternative
setups improved magnitude agreement while increasing phase disagreement.
These numbers describe this particular reference geometry and sweep.

| Output folder | Contents |
| --- | --- |
| `line2d`, `anchorline` | 3.42 mm straight trace, 2D and separately refined 3D |
| `short2d`, `shortanchor` | 1.71 mm straight trace |
| `striphybrid`, `stripfull`, `stripcontrol` | 75 µm end regions with 2D, 3D and control middle segments |
| `checkhybrid`, `checkfull`, `checkcontrol` | 100 µm end regions with the same three middle segments |

## Optional extruded mesh controls

* `port_strip_mm` confines the extra grid lines from `edge_refinement_mm`
  to a short region at each end of an extruded cutout. Each end uses its own
  trace edges. The two regions must be disjoint. Without this setting, the
  grid lines run through the entire cutout. This changes meshing only.
  `port_refinements` separately controls the transverse impedance correction.
  Hybrid studies accept these options inside `window` along with
  `local_port_mesh` and `port_audit`.


* `bisect_mesh: true` splits long edges shared by adjacent triangles until
  planar edges meet `mesh_mm`. It avoids background grid crossings and excludes
  `anchor_grid` and Gmsh. It does not remove small edges in the input contours.
* `air_cells` subdivides each air layer uniformly from 1 to 16 cells.
* `max_dielectric_step_mm` increases the count per dielectric ply as needed
  with uniform grading. The minimum is `cells_per_ply`, the maximum 32.
  Inspect `mesh.z_planes_mm` for the actual extrusion levels.
* With `large_mesh: true`, a single worker and the extruded mesher, the two
  budgets default to 65,000 each. Set `max_tetrahedra` up to 300,000 and
  `max_free_edges` up to 340,000 explicitly for larger runs. These budgets
  do not ensure that the factorization fits in memory.

## Parallel trace coupling

The following benchmark uses the same pinned board and single-ended port order
as the isolated bus. Run from the repository root after generating the isolated
screen. The coupled solve and the isolation check read the board independently.

```sh
python -m benchmarks.lpddr5_coupled runs/lp5src/lpddr5-testbed.kicad_pcb
python -m benchmarks.lpddr5_isolation runs/lp5src/lpddr5-testbed.kicad_pcb
```

The extraction groups straight segments by layer and direction, reverses
opposing endpoints, and considers equal-width neighbors with edge gaps up to
0.35 mm and overlaps at least 0.25 mm long. It skips overlaps obstructed by
another parallel segment and gives closer pairs priority when intervals
conflict. Each selected span occurs once. The rest of each route stays in the
isolated line model. Arc lengths remain in the graph. Projected coordinates retain ten decimal
places in millimetres to avoid cumulative rounding error. Gaps are rounded to
10 nm. When a cut would leave a nonzero section shorter than one micrometre,
the shared section is shortened by one micrometre at that end, preserving
the leftover length as an independent trace.

The solver derives even and odd propagation from a 1 mm two-conductor FEM
section. It stamps the resulting four-terminal admittances into a sparse
network with lumped resistors and solves for every matched excitation.
The isolation check substitutes identical independent propagation for both
modes while retaining all the additional graph nodes and compares every
entry against the isolated Touchstone file.

Outputs under `runs/lp5coupled` include the following files.

* `parallel.s186p` contains 40 frequency samples from 0.2 through 8 GHz.
* `overlaps.csv` lists the 411 spans, covering 853.3 mm of 2939.8 mm total
  conductor length. All 75 signals participate somewhere.
* `strongest.csv` lists the strongest single-ended transfer to another
  signal for each driven pin. This includes intentional differential partners.
  Use the port map before interpreting a transfer as interference.
* `summary.json` records coverage, residual and independent file readback.
  `isolation.json` reports the graph subdivision check.

This screen omits simultaneous coupling to multiple neighbors, coupling across
layers, launch fields, via discontinuities and nonuniform return paths.
Omitted interactions can produce artificial zeros. No measured DDR reference
is available for this result.

## Matched-width partition check

After preparing the windows with `lpddr5_window --all`, run
`python -m benchmarks.lpddr5_partition` and then
`python -m benchmarks.acceptance`. These runs explicitly opt into the larger
mesh budgets. The single volume and all three sections use the same 3.51 mm
transverse extent, 0.35 mm planar pitch, 0.08 mm maximum dielectric step and
four air subdivisions. The cuts are 1.56 and 4.98 mm from the near port.
Independent triangulations and modal truncation remain sources of error.

The joined solve used 296,280 tetrahedra and 331,942 free edges. The matched
split changed differential transmission by up to 0.132 dB and 5.03 degrees
and far-end complex reflection by 0.0623. All three exceed SI-1 limits.
Comparing the original and refined joined volumes also shows a 0.393 dB
change. The joined reference itself still needs a convergence study.

## Simultaneous neighbors and a hybrid via transition

Start from the same pinned layout, `lp5bus` port map and the `step40.json`
study generated by the window and refinement commands above.

```sh
python -m benchmarks.lpddr5_returns
python -m benchmarks.lpddr5_multi runs/lp5src/lpddr5-testbed.kicad_pcb
python -m benchmarks.lpddr5_multi runs/lp5src/lpddr5-testbed.kicad_pcb --transition runs/lp5/return26_intact
python -m benchmarks.lpddr5_multi runs/lp5src/lpddr5-testbed.kicad_pcb --transition runs/lp5/return26_open
python -m benchmarks.lpddr5_effects
python -m benchmarks.acceptance
```

The multi-conductor screen sweeps segment endpoints and groups consecutive
parallel tracks on one layer, allowing unequal widths. Neighbor gaps are
limited to 0.35 mm and the joint interval must be at least 0.10 mm.
The older pair study uses 0.25 mm so the coverage change combines several
model changes. For each cross-section the electrostatic FEM computes mutual
capacitance, inductance and conductor loss. Unequal widths use the surface
loss operator normalized by per-trace DC resistance. A transfer matrix
propagates all conductors together. The resulting multiport admittance
is stamped once per joint span. This is an engineering approximation with
no calibrated high-frequency loss data for the routed board.

The 40-point screen covers 976.2 mm of 2939.8 mm in 639 joint spans and
144 cross-sections. Groups range from two through eight conductors.
About 249.4 mm participates in groups of three or more. Short overlaps,
nonparallel sections, adjacent layers and coupling beyond the gap cutoff
are omitted. This length fraction is not a measure of electromagnetic accuracy.

### Return-path sensitivity

The `open_return_barrels` cutout option accepts distinct reference via names
from a previous run's `via_geometry`. Verify the net and center coordinates
for the exact board revision. It removes plating only, retaining the air bore,
lands and plane openings. Backdrilled barrels are excluded. The benchmark
opens via1 at (0.48, 1.78) mm in the rotated window. Opening both returns
disconnects the reference in this window and is rejected.

The 3D run models mutual fields of the two RDQS0 signal vias and the local
returns together. The fault and intact cases have the same mesh at each of
three planar pitches (0.35, 0.30 and 0.26 mm). Both successive refinements
passed the differential limits in each state. The finest window has 146,640
tetrahedra. The peak change in complex local SCD21 from the open barrel
was 0.0715 versus 0.0721 on the coarsest mesh. These results do not
establish convergence of the larger two-transition joined volume.

The hybrid study cuts the two routed nets at board Y coordinates 86.22 and
87.78 mm. It removes the intervening ideal via branches and trims the straight
lines before inserting the 50 ohm four-port field solution. All other vias
remain ideal. This is specific to the pinned breakout. Nearby floating copper
in the window does not have extra external ports. The 3D model has PEC sheets,
truncated planes and no measured fixtures. It cannot validate via crosstalk
between independent DDR lanes.

The two hybrid files under `runs/lp5multi/return26_{intact,open}/multi.s186p`
use 11 direct or residual-checked samples at 3 to 8 GHz. The baseline
`runs/lp5multi/multi.s186p` uses 40 samples at 0.2 to 8 GHz. See
`runs/lp5multi/report.html` for shared-frequency comparisons and
`runs/lp5/returns.json` for local convergence and fault metrics.
The maximum complex change in U1-to-J1 SCD21 is 0.0606. SDD21 changes by
0.0134. These are dimensionless absolute differences, not dB errors or
measured predictions. Port ordering is in `runs/lp5bus/ports.csv`.

## Joint fields for branched DQ vias

Run the intact RDQS0 and isolated bus studies above first. The following
commands add four independent three-signal windows to the intact hybrid
screen. They use the pinned testbed and the standard runs directory.

```sh
python -m benchmarks.lpddr5_clusters
python -m benchmarks.lpddr5_cluster_mesh
python -m benchmarks.lpddr5_cluster_walls
python -m benchmarks.lpddr5_multi runs/lp5src/lpddr5-testbed.kicad_pcb --transition runs/lp5/return26_intact --clusters runs/lp5clusters
python -m benchmarks.lpddr5_cluster_report
python -m benchmarks.acceptance --enforce
```

The discovery pass examines 178 signal vias and records the selected geometry
and exclusions in `runs/lp5clusters/plans.json`. This is a board-specific
rule for a four-branch fanout. It searches rows for adjacent vertical routes
with a ground via and enough straight trace at the two cuts. The candidate
faces are 1.10 mm before and 0.36 mm after the via row. The three-signal
limit controls memory. The 12 automatically selected DQ vias plus the two
separately prepared RDQS0 vias give 14 of 178 signal vias with field models.
The remaining 164 use ideal connections. The discovery exclusions include
the separately prepared RDQS0 pair.

Each 12-port solve uses one F.Cu input and three outgoing terminals per
signal on F.Cu, B.Cu and In3.Cu. The PEC bus API accepts
`far_branch_layers` as a list of additional layer stacks after `far_layers`.
The matrix order follows the net list at the near face, then each far stack
in order. Branch windows use sheet feeds with inverse-distance weighting
between the two stripline references. The solver checks electrode and
return connectivity. Neighboring resistor pads are present as unloaded
copper. The local extent truncates nearby traces and return planes.

The network assembly verifies the board revision, terminal coordinates,
nominal widths, grid, numerical integrity and removal of every replaced
ideal connection. The saved hashes bind each inserted response to its plan
and cropped board. Each group uses an independent local solve. Coupling
between different groups is still approximated by the routed line model.

Inspect `runs/lp5multi/return26_intact/clusters/multi.s186p`,
`report.html` and `changes.csv`. The report compares 72 cross-signal
transfers in the four groups with the same bus using ideal DQ vias.
The largest complex change was 0.345 between A.DQ4 and A.DQ6 at 6 GHz.
This is sensitivity to a modeling choice, not a measurement.

**The boundary check failed in all four windows.** At 3, 5.5 and 8 GHz,
refining the vertical mesh in two steps changed individual complex entries
by at most 0.0088. At 3, 6 and 8 GHz, changing magnetic transverse walls to
first-order radiation gave peak changes of 0.278 to 0.282 across the four
matrices. The internal 0.02 screening threshold detects this sensitivity.
Neither wall choice has been established as the physical reference.
Wider domains with additional ground connections and a hardware comparison
are needed before using these results for crosstalk limits.

## Additional strobe paths

After the intact transition and DQ cluster runs, use the following commands.

```sh
python -m benchmarks.lpddr5_strobes
python -m benchmarks.lpddr5_multi runs/lp5src/lpddr5-testbed.kicad_pcb --transition runs/lp5/return26_intact --clusters runs/lp5clusters --strobes runs/lp5strobes
python -m benchmarks.lpddr5_vna_control
python -m benchmarks.acceptance
```

The second B.RDQS0 field window includes the diagonal breakout. A.RDQS1
adds a window with one local ground barrel. The assembly follows the route
between mapped near and far terminals and rejects loops, ambiguous cuts,
unexpected branches and residual connections to a replaced node. These are
pinned windows on this layout. The updated 186-port file is
`runs/lp5multi/return26_intact/clusters/strobes/multi.s186p`.

Seven field blocks now cover 18 of 178 signal vias. The remaining 160 vias
use ideal connectivity. No return-plane continuity beyond the windows is
assumed validated. B.RDQS0 passed the three-frequency vertical mesh checks.
A.RDQS1 initially failed the reflection-change checks. Two additional
refinements at every sample passed. The insertion uses a maximum dielectric
step of 0.035 mm and ten air subdivisions for A.RDQS1. This selection follows
inspection of the coarser results. Wall and fixture sensitivity remain open.

The synthetic control compares a named four-port reduction with a separate
scikit-rf subnetwork of the same matrix. It checks port mapping and arithmetic
only. See [the measurement workflow](ACCEPTANCE.md) for physical comparisons.
