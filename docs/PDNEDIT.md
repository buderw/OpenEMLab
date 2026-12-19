# PDN planning and review

Run the [synthetic example](../examples/pdnedit.json) against an existing KiCad board with a rectangular outline.

```sh
python -m emlab pdnedit examples/pdnedit.json -o runs/pdnedit
```

The Python builder creates a JSON-compatible `plan.spec` and can apply it to a simulation copy.

```python
import json
from pathlib import Path
from emlab.pdnedit import Plan, inspect
s = json.loads(Path("examples/pdnedit.json").read_text())
print(inspect(s["board"]))
plan = Plan(s["board"], s["dc"], window_mm=4, limit_A_mm2=110)
plan.repair(4).plane("VDD", "B.Cu", [21, 7, 100, 13])
result = plan.run("runs/plan")
```

Inspect the input first. The repair operation accepts explicitly selected one-based straight segment IDs whose copper island matches the segment on a split net without a modeled pad or via connection. Confirm their intent before removal. Repair must precede all other operations. IDs for subsequent edits are relative to the remaining objects.

A plane is an added rectangular fixed fill with bounds [xmin, ymin, xmax, ymax] in mm. No automatic thermal relief or antipad synthesis is performed. The other operations use [board editor](BOARDEDIT.md) syntax in board coordinates. The edited board must pass the editor checks including complete net connectivity. The initial board must support a DC solution. Keep fills fixed during replay. This tool exports a simulation copy and leaves the original untouched.

The DC subobject follows the board solver. Compare drops and losses at unchanged source and load definitions. The hotspot scan bins triangle centroids and barrel centers in square cells aligned to the coordinate origin. Each row in `windows.csv` covers one net and layer or layer pair. Ranking sums dissipated power only in samples at or above the screening threshold. Barrel current density is a plating-area average. Refine the sheet mesh before selecting windows for local 3D analysis. No 3D extraction, AC resonances or safety thresholds are implied.
