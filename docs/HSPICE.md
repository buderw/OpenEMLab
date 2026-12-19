# HSPICE batch handoff

Run the local terminal command from the project root to export the [sample circuit](../examples/circuit.json) into a new directory.

```sh
python -m emlab.hspice examples/circuit.json runs/hspice_export
```

To run a licensed installation explicitly, add `--executable` followed by the absolute path to your trusted HSPICE binary. Choose a fresh output directory for each attempt. Optional `--timeout` sets the process timeout in seconds. Python users can call `hspice.batch(spec, folder, executable=absolute_path)`. No executable is accepted through the JSON input or workbench.

The adapter validates the existing circuit subset and probe. It produces study.sp with operating point analysis, optional AC magnitude and phase and optional transient voltage. The external AC sweep uses linear spacing with the same point count and endpoints as the internal log sweep. Align frequency grids before comparing. Device defaults and transient integration can differ.

The batch process uses the [Synopsys command-line interface](https://www.synopsys.com/content/dam/synopsys/verification/hspice-quickrefcard-M-2017-03.pdf#page=2) and [SPICE print commands](https://cisl.columbia.edu/hspice/Basics/Commands.htm). Inspect console.txt and study.lis after a run. The adapter checks exit status, listing existence and common error markers. It does not parse results or establish numerical validity. [Tests](../tests/test_hspice.py) use a stand-in process only. No licensed executable was run.
