# Python reliability adapter

Use a caller-owned PySherlock client connected to an existing project and assembly. The adapter is available only from Python. It does not launch software, manage credentials, import projects or configure lifecycle events. Install compatible PySherlock bindings in the calling environment. Running analyses updates the selected project and can consume licensed resources.

```python
from emlab import sherlock

responses = sherlock.run(client, "Demo", "Board",
                         {"Operation": ["Thermal cycle"]},
                         ["PTHFatigue", "ThermalDerating"])
```

Use phase and event names already defined in the project. The adapter dispatches one [PySherlock analysis request](https://sherlock.docs.pyansys.com/version/stable/examples/gallery_examples/04-analyses/run_analysis.html) per selected type. SemiconductorWearout and ComponentFailureMode are also available. Inspect raw return values in responses. Exceptions propagate and interrupt the sequence without undoing earlier calls.

To request an optional [project archive](https://sherlock.docs.pyansys.com/version/stable/examples/gallery_examples/03-exporting/export_project.html), pass archive as an unused absolute ZIP path visible to both client and server. The request includes result files and archived results across the project. Treat the ZIP as sensitive. Export is disabled by default.

[Tests](../tests/test_sherlock.py) use injected enum and client doubles. Live execution, licensing and archive contents remain unverified.
