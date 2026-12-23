# Optional Allegro and AEDB bridge

This terminal-only adapter uses the [PyEDB gRPC Edb interface](https://edb.docs.pyansys.com/version/stable/autoapi/pyedb/grpc/edb/Edb.html) and its [net database](https://edb.docs.pyansys.com/version/stable/autoapi/pyedb/grpc/database/nets/Nets.html). Install a compatible PyEDB and licensed Ansys translation environment separately. Verify vendor licensing and supported board versions locally. No vendor tool is launched from the workbench.

```sh
python -m emlab.edbbridge board.brd --out runs/board-inventory
python -m emlab.edbbridge project.aedb --out runs/translated --ipc-settings dielectric.json
```

Use a new folder. The tool copies the .brd or complete .aedb into staging, opens the copy, records signal and supply classifications, and closes the session. A BRD must be self-contained. The staging directory contains design data. Keep all outputs private unless you have permission to share them.

Specify --host and --port for an existing trusted gRPC endpoint with access to the exact same absolute staging paths. Omit both to use local PyEDB. The default `--backend auto` tries gRPC first and falls back to the local PyEDB .NET constructor with `grpc=False` on import or startup incompatibility. Force either API with `--backend grpc` or `--backend dotnet`. Check `inventory.json` for the backend used. A remote connection exposes the staged design to that endpoint.

The optional settings file is a JSON object such as `{"dielectrics":{"CORE":{"er":4.05,"tan_delta":0.013}}}`. Use your own layer names and values. Translation invokes the vendor IPC exporter and then the [strict IPC-2581C reader](IPC.md). Unsupported dialects or geometry can stop here. Compare the net inventory, pins, stackup, copper, drills and voids with the original. The top-level imported.kicad_pcb appears only when imported copper nets match and connectivity checks report no splits or unresolved terminals. Intermediate geometry is for inspection.

[Tests](../tests/test_edbbridge.py) use a substitute database and synthetic IPC geometry. Native Allegro conversion, actual AEDB projects and remote endpoints still require independent validation.
