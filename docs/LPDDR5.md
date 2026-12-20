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

## Optional extruded mesh controls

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
