# Testing shared return planes

From the repository root in the OpenEMLab Python environment, run the
[two-pair example](../examples/boardflow_return_bank.json).

```powershell
python -m emlab.boardflow examples/boardflow_return_bank.json -o runs/return_bank
```

The synthetic four-layer board has two differential pairs, two via banks and
two ground sheets. The signals move from the top foil to the bottom and back.
The example uses a short frequency grid and coarse mesh for a quick check.
For a smaller four-port test, use [boardflow_returns.json](../examples/boardflow_returns.json).

| File | What to check |
| --- | --- |
| `route_plan.json` | Inspect `via_contacts`, section bounds, coordinates, via names, signs and joins. |
| `channel.s8p` | Single-ended network with shared return impedance. |
| `uncoupled.s8p` | Same local Maxwell sections and bundle models with ordinary joins. Local coupling remains enabled. |
| `plane_impact.csv` | Per-lane changes relative to the control, including insertion loss, return loss, power-sum crosstalk and delay. |
| `internal_plane.json` | Check contact ordering, incidence, bare resonances, plane residual and connection residual. |
| `report.html` | Review the channel and the changes due to shared return impedance. |

## Configuring boardflow

Add a `via_coupling` object to a [boardflow job](BOARDFLOW.md). Choose adjacent
return foils belonging to the job's reference net. Use the converted layer
names for imported boards.

```json
{
  "via_coupling": {
    "reference_layers": ["In1.Cu", "In2.Cu"],
    "radius_mm": 0.52,
    "mesh_mm": 0.38,
    "stitch": {"r_ohm": 0.002, "l_h": 8e-11, "radius_mm": 0.23}
  }
}
```

The numbers above belong to the synthetic fixture. Choose the contact radius,
stitch impedance and mesh pitch for your design. The solver intersects the two
return sheets, retaining openings, then computes the parallel-plate impedance
between distributed contacts on that overlap. Signal via centers can fall in
antipads. The contact circle has to reach conducting mesh nodes around the hole.
The resulting contacts must remain independent. Each reference via with
lands on both selected sheets contributes the specified series R and L as a
shunt between the planes.

The first selected return foil has weight 1 and the second has weight 0.
For an exterior signal, boardflow uses the adjacent return foil. Provide
`layer_weights` for signal layers with ambiguous returns. A value of 0.7
assigns 70 percent of the return current to the first foil. The signed
transfer at a via is the incoming weight minus the outgoing weight. Equal
weights give no transfer. Consecutive stacked barrels at one position form
one transition. These fractions are assumptions, so vary them during review.

For a separately modeled plane pair, replace `reference_layers`, `mesh_mm` and
`stitch` with a `plane` job object without ports, plus `layer_weights` for
all participating signal layers. Keep `radius_mm`. External plane coordinates
must match the unrotated imported board in millimetres. The boardflow job
generates the contact list. Use one connected overlap, up to 32 plane contacts,
32 shunts and 1,400 plane mesh nodes. Select a smaller plane region in a
separate model when needed.

## Connection model

Each transition uses the join after its local window, or the preceding join for
a final window. Multiple vias in the same window use the same section currents.
The plane impedance is evaluated at every channel frequency. The signed
incidence matrix M maps section currents to plane contacts. The solver enforces
current continuity and a voltage drop of Mᵀ Zplane M I simultaneously across
all selected joins. Mutual terms therefore affect reflections at earlier
and later transitions. The [regressions](../tests/test_distributed_returns.py)
check the zero-impedance case and a closed-form coupled series circuit.

For manual OSFP jobs use `internal_plane` with `plane`, `joins` and
`incidence`. Joins are increasing one-based section numbers after hybrid
expansion. Each incidence row corresponds to one contact, with columns grouped
by join and then by conductor in P,N lane order. Use fixed section meshes.
Run separate convergence studies and keep external terminal coupling disabled.

**Accuracy limits.** This is a network approximation. It does not recompute
local 3D fields in response to the global plane solution. Local return
inductance can overlap the plane model. Check sensitivity to contact radius,
stitch impedance, window boundaries and mesh. Inspect the control and
compare against independent data before relying on absolute crosstalk.
The examples validate implementation behavior on synthetic geometry only.
