# Shared rail schematic and routing

Run `python -m emlab codesign examples/codesign.json -o runs/codesign`. A voltage source and a resistive load share two ordered nets. Their designators, pin polarity and positions define both a two-layer KiCad simulation coupon with straight top traces and a SPICE DC circuit. The source and load pads are ideal 1 mm squares. Set length, rail pitch, widths, mesh pitch and foil thickness in mm.

Each edit extracts loop resistance at 1 A, solves the loaded circuit with that resistance and checks the two-dimensional copper solution again at the resulting load current. The report records revisions and the final output contains design.kicad_pcb and circuit.cir. Circuit nodes src, out and 0 represent the source, load and return after collapsing the two traces to one loop resistor.

Use the [local Python console](WORKFLOW.md) for interactive changes.

```python
from emlab.codesign import Design
spec = json.loads(Path("examples/codesign.json").read_text())
spec.pop("changes")
d = Design(spec)
print(d.change(widths_mm={"VDD":1.6,"GND":1.6}))
print(d.change(length_mm=45))
d.undo()
d.export("runs/selected-rail")
```

Only successful edits enter the history. Undo removes the last accepted edit. The editor handles one DC source and one resistor, with fixed copper resistivity and ideal contacts. It does not route arbitrary schematics or solve high-frequency parasitics. Check mesh refinement before using small differences.
