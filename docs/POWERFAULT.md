# Power-tree revisions and fault effects

Run `python -m emlab powerfault examples/powerfault.json -o runs/powerfault`. The [example](../examples/powerfault.json) reuses a [power tree](POWERCHAIN.md) and phase file. Named changes apply sequentially to a copy. The before value must match exactly. Specify a stage and item for each change. Supported fields are branch resistance, device current, stage efficiency, dropout voltage and idle current. For stage attributes the item is the stage name.

The solver reruns baseline and revision, then applies one fault at a time to the revision. A resistance increase reruns the DC equations. A stage outage propagates to all dependent loads. The remaining loads are unresolved because unloading can shift other voltages. No failed solve is scored as a pass.

Review effects.csv for changes relative to baseline and summary.json for the revision log and case order. Counts include repeated effects on the same load in different faults. Interpret within_limits against configured limits only. This is a single-fault design review aid. It omits dynamic switching, redundant supplies, backfeed and protection. It does not establish safety compliance.
