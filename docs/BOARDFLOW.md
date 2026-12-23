# Extracting routed channels

Run the synthetic examples from the project root with the OpenEMLab Python environment.

```powershell
python -m emlab.boardflow examples/boardflow.json -o runs/transition
python -m emlab.boardflow examples/boardflow_ipc.json -o runs/bend
python -m emlab.boardflow examples/boardflow_bank.json -o runs/bank
```

The [KiCad example](../examples/boardflow.json) crosses a via pair and a reference clearance.
The [IPC-2581C example](../examples/boardflow_ipc.json) includes diagonal tracks.
Inspect `route_plan.json` for ordered primitives, branch checks, pad layers,
backdrill metadata and section boundaries. The channel solver writes
`report.html`, `channel.s4p` for one pair, a differential Touchstone file and
per-lane results. [Eight ordered pairs](../examples/boardflow_bank.json) produce `channel.s32p`. Use fresh output directories.

## Input and scope

List `nets` as an array of [P,N] pairs in physical order. Use a KiCad path
or a board object with `format` and `file` for IPC or EDB. [Gerber X2 with drills](VIA_IMPORT.md) uses `format`, `bounds_mm`, `stackup` and `drills`. Use `--plan-only` to inspect geometry before solving. The `ipc` path uses the existing
[IPC importer](IPC.md). For local licensed translation use
`{"format":"edb","file":"example.aedb","backend":"auto"}`.
The [EDB bridge](EDBBRIDGE.md) accepts Allegro BRD or AEDB, stages a copy,
exports IPC and checks connectivity. Its import limitations still apply.
Inspect converted copper and specify `via_padstacks` using the converted via
numbers for drill metadata absent from the export. Verify IPC axis reversal.

The tracer expects a single unbranched centerline for each signal and coincident
track endpoints at each via center. A straight aligned bank can have arbitrary
orientation. Mixed routes need uniform, horizontal leads at every join and
increasing X from near to far. The planner projects changes in signal copper,
drills and enclosed reference voids onto X, expands them by `feature_margin_mm`
and merges overlaps. It uses the source copper in 3D windows, including curved
tracks tessellated by the importer. Uniform spans use the coupled bundle model.
Set `side_margin_mm` for lateral clearance or specify `bounds_mm` explicitly.
The default end planes are the common span of routed endpoints.
Verify these planes before comparing delay. Large bends can require large 3D windows.
Branching buses, arbitrary join angles, long curved runs reduced to 2D, and
automatic recovery of missing fabrication details are outside this workflow.

## Launch ports

Use `launch_ports` in a cutout or boardflow job. List one entry per conductor
in the same order as the signals. Supply either end or both ends.

```json
{
  "launch_ports": {
    "near": [{"pin":"J1.1","return_pin":"via1"},{"pin":"J1.2"}]
  }
}
```

The pin is an outer SMD contact. An omitted return selects the nearest
reference pad or plated via on that face. The lumped voltage integral rises
one air cell above the pad, traverses the air mesh and descends to the return.
Inspect `ports[].path_mm` and `return_pin`. This path can add inductance.
Vary `air_cells`, mesh spacing and the return selection. Use first-order
extruded sheet meshes and static opposite feeds. Connector bodies, balls
and coaxial modal terminations require separate models.

## Optional CPU solver and sweep

Install `python -m pip install pypardiso==0.4.7` in an environment with compatible
MKL runtime libraries. Select `"factorization":"pardiso"` inside `window` or a
cutout job. Use one frequency worker and set `MKL_NUM_THREADS` before starting
Python if needed. PyPardiso factors the equivalent real block system, doubling
the matrix dimension and potentially increasing peak memory. Compare wall time
and peak memory with SuperLU on your target mesh. The solver checks residual,
reciprocity and sampled passivity before applying perturbative conductor loss.

Use `"adaptive_sweep":{"interpolation":"aaa","tolerance":0.001}` for a
shared-denominator [adaptive sweep](ADAPTIVE.md). Independently verify
resonances, weak coupling and passivity. [Local Gmsh refinement](LOCAL_MESH.md)
supports both backdrill tips on sheet models.

## External plane coupling

Add `plane_coupling` at the boardflow, OSFP channel or cutout level.
Set `plane` to a [plane-pair job](../examples/planes.json) object and
`incidence` to a signed real matrix with one row per plane contact and one
column per single-ended terminal, near conductors first. For a four-port
network, `[[1,0,0,0],[0,1,0,0]]` routes the two near-end currents through
two contacts. Choose signs and weights according to the actual return paths.

For incidence M, the model adds Mᵀ Zplane M in series at the channel terminals.
The plane solve uses the exact channel frequency grid with up to 32 contacts.
The wave-domain connection accommodates singular open and through networks.
Use a separate adjacent plane pair and exclude impedance already present in
the channel. The mapping is user supplied. This is an external return network
approximation. Local field plots and loss fractions remain those of the original
cutout. It omits distributed feedback at interior vias and requires the
[plane solver's geometry assumptions](PLANES.md).
