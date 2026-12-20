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
  budgets default to 65,000 each. Set `max_tetrahedra` up to 150,000 and
  `max_free_edges` up to 160,000 explicitly for larger runs. These budgets
  do not ensure that the factorization fits in memory.
