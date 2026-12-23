# Reducing the cutout stack

Set `"reduce_to_reference_planes": true` in a [cutout](CUTOUT.md) to omit layers shielded from all selected signals. The default keeps the complete stack. This option targets vertical mesh cost on multilayer coupons. The importer still validates the board and builds the common XY mesh before reduction.

The solver finds the full span of selected signal copper inside the window, including pads. Starting just outside that span, it searches toward each board face independently. The first qualifying foil on each side stays in the mesh, along with every layer between the two foils. If a side has no qualifying foil, the mesh extends to that board face.

A qualifying foil must belong to `reference_net` and cover the entire rectangular window both in the imported copper and after curve simplification. A slot, antipad or drill opening disqualifies that foil. By default, even a plated ground via disqualifies every foil it pierces. The search can continue to a more distant intact plane. A through via in the window therefore keeps the entire stack. No barrel is shortened and explicit feed layers must remain inside the retained stack.

With reduction enabled, `"clamp_reference_vias": true` allows plated
through vias on the reference net with a land on the shielding plane.
The coverage test fills only their bores in both original and simplified
copper. Slots, excess clearances, backdrilled vias and intentionally open
barrels still block reduction at that foil. The solver shortens eligible
barrels in the retained view and reports their names in
`shield.clamped_reference_vias`. Compare to a full-stack solve before use.

## Interpreting results

Inspect the `shield` entry in the solver result. It lists `original_layers`, `retained_layers`, `removed_layers`, `upper_plane` and `lower_plane` in KiCad stack order. A null plane means no qualifying foil on that side. An empty removal list means the full stack was needed or the qualifying planes were already outermost. Port and field Z coordinates start at the first retained foil. Air remains outside both retained faces.

In the PEC sheet model, tangential electric field vanishes on the intact plane, isolating the unexcited region behind it. The optional conductor perturbation also starts from these PEC fields. Finite penetration through real metal, coupling around the window edges and missing features in the source layout can invalidate this assumption for hardware. Compare a tractable window with reduction enabled and disabled, keeping the feed settings and mesh fixed.

## Synthetic check

Run `.venv\Scripts\python.exe -m pytest tests/test_shield.py -q` from the project root. The [regression](../tests/test_shield.py) uses the [four-layer fixture](../examples/stackup.kicad_pcb) at 2 and 5 GHz, driving In1.Cu against F.Cu. The intact In2.Cu sheet shields the final dielectric and B.Cu. At 0.5 mm pitch and one cell per ply, the mesh drops from 3,402 to 2,916 tetrahedra and from 4,019 to 3,397 free edges. The test checks every real and imaginary S entry to absolute tolerance 1e-9 in both PEC and first-order conductor modes.
