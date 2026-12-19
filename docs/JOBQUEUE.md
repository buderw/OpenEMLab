# Shared parameter queue

Run `python -m emlab jobqueue examples/jobqueue.json -o runs/jobqueue` for a local threaded grid. Each worker runs whole cases independently. The [example](../examples/jobqueue.json) ranks busbar cases by user priority and preserves grid order in the final report. Higher integers run first. A failed case blocks collection and reports its case index.

## Use multiple machines

Use a new path on a trusted shared filesystem supporting atomic directory creation and rename. Install the same environment and revision on each machine. Substitute your mounted path for `shared/batch1`.

```sh
python -m emlab.jobqueue stage shared/batch1 --input examples/jobqueue.json
python -m emlab.jobqueue work shared/batch1
python -m emlab.jobqueue status shared/batch1
python -m emlab.jobqueue collect shared/batch1 --out runs/collected
```

Stage once. Start the work command on each participating machine after staging finishes. Each process claims pending jobs until none remain. Check status before collecting. The queue stores complete numeric input settings and returns selected metrics and warnings. Only self-contained busbar, magnetics, heatnet, wavecell and vibration cases are supported. The queue uses shared storage and does not transfer external geometry files or launch remote processes.

A crashed worker can leave a claimed case without results. After all workers exit, stage a fresh queue to repeat the sweep. Use separate folders for results and queues. Local regression tests cover concurrent execution and interleaved worker calls. Multi-host filesystem semantics depend on your installation.
