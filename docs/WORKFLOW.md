# Linked models and local Python sessions

Run `python -m emlab workflow examples/workflow.json -o runs/workflow`. The example varies transformer load and sends winding losses to a thermal resistance. The rise should equal loss divided by exposed area and film coefficient. The output table includes the original measurements and filtered columns.

Each uniquely named step uses a study supported by the experiment engine. Steps execute in order for every sweep point. A link writes an earlier scalar result into an existing numeric setting using a dotted path. List indices start at zero. Optional scale and offset apply in that order. Keep units consistent. Feedback loops need a dedicated coupled solver.

Select output columns by model and measurement path. A reusable view reads a column, applies filters in order and adds a column and chart. Supported filters are scale, offset, trailing moving_mean with a shorter initial window, and difference_from a zero-based row. Filtered columns can feed later views. Samples are equally weighted.

## Python extensions

Start a local terminal with `python -m emlab.workflow` to get a Python console with a session, or use this script. The console runs with your local Python permissions. The web interface accepts only built-in studies and data.

```python
import json
from pathlib import Path
from emlab.workflow import Session

spec = json.loads(Path("examples/workflow.json").read_text())
with Session() as session:
    session.run(spec)
    session.register("fixed", lambda settings: dict(copper_W=0.5))
    spec["steps"][0]["study"] = "fixed"
    session.run(spec)
    session.save("history.json")

with Session.resume("history.json") as previous:
    print(previous.history[0]["rows"])
```

A saved session contains input settings and result history. Re-register custom callables after loading. Sessions do not attach to a vendor desktop or start remote services.
