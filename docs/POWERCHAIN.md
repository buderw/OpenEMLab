# DC regulator trees

Run the [synthetic three-stage example](../examples/powerchain.json) from the project root.

```sh
python -m emlab powerchain examples/powerchain.json --out runs/powerchain
python -m emlab rails runs/powerchain/rails.json --out runs/replay
```

The first run estimates input power, package heating and distribution losses. The second replays the converged current demands as fixed loads and generates the rail diagrams and DC SPICE deck. Re-run the tree whenever the layout, load or regulator changes.

## Connect a schematic to a layout

1. Define each package and its stages. Give each stage a globally unique name, a setpoint in volts and device loads in amperes. Optional minimum and maximum load voltages drive violation counts. Omit `from` to draw from the ideal common input or name the upstream stage. A package may contain both buck and linear stages.
2. Enter the layout's extracted DC branches for each stage under `layout`. Use the same branch definitions as the rails study. Map each device and downstream stage name to a positive and negative terminal pair in `pins`. Specify one `sense` pair for feedback. Ground each domain at node `0`. Repeated node names in different domains are independent.
3. Supply a [phase table](../examples/powerchain.csv) via `file`. The UTF-8 CSV header must match the example. Rows group by stage even when interleaved. Each phase supplies its positive and negative nodes, relative sharing weight and current limit. Setpoints must match the schematic. Linear stages require one output. Export or transcribe the settings first if the source is an SPD database. The study does not parse SPD or extract geometry.
4. Inspect the stage headroom, package dissipation, device voltage limits and branch currents. The chart uses breadth-first supply order starting with root stages in input order. The reported efficiency credits only end devices. Branch losses include any series components in the layout.

## Operating point and limits

For each buck, input current equals total phase terminal power divided by efficiency and input voltage, plus optional `idle_A`. Enter efficiency as a fraction excluding idle current. Linear stages draw their output current plus idle current. They require input voltage at least equal to output terminal voltage plus `dropout_V`.

Each iteration solves downstream stages first and uses their input currents as additional upstream loads. The next iteration uses the resulting pin voltages. The initial guess uses nominal upstream setpoints. The relative input-voltage tolerance is 1e-11 with a 100-iteration ceiling. Failure to converge, nonpositive operating voltages, insufficient headroom or a failed power balance stop the run. A converged solution does not establish dynamic stability.

The DC model assumes independent rail returns, fixed sharing, ideal regulation and no reverse power. Current and load voltage ratings flag violations without clipping. There is no switching ripple, pulse skipping, transient response or operation in dropout. Use a common network model when return impedance couples different supplies.
