# Variable-count differential channels

Run either synthetic example from the repository root.

```sh
python -m emlab channels examples/channels.json -o runs/channels
python -m emlab channels examples/channels_3d.json -o runs/hybrid3
```

The first example sweeps three coupled microstrip pairs from 100 MHz to 40 GHz.
Change the top-level `lanes` to resize the uniform bundle. In the workbench,
select the variable lane study and edit the lane count. The second example
uses three routed pairs and a locally refined 3D via window at three frequencies.
Its sparse sweep exercises the workflow and cannot resolve broadband resonances.

The original [OSFP command](OSFP.md) uses the same implementation. Omitting
`lanes` selects eight pairs. Keep the same lane count and polarity through
all sections. Supply one P/N net pair per lane for board sections and adjust
the cutout bounds to cover the selected geometry. For a full Touchstone
section, list the source port numbers in `order` using the following convention.

## Port map

For N differential pairs, `ports.csv` lists the 4N single-ended ports.
Number near-end P then N for each lane in sequence, then repeat at the far end.
For three lanes, lane two uses ports 3, 4, 9 and 10.

| Pairs | Full network | Differential block |
| ---: | --- | --- |
| 1 | channel.s4p | differential.s2p |
| 3 | channel.s12p | differential.s6p |
| 8 | channel.s32p | differential.s16p |
| 32 | channel.s128p | differential.s64p |

Use the full network for mode conversion and cascading. The differential
file contains SDD with matched common modes. Ports 1 through N are near,
then N+1 through 2N are far. Its reference impedance is twice the single-ended
value (100 ohms by default). Each `lane1.s4p`, `lane2.s4p` and so on keeps
one pair with the other lanes matched. Independent four-port inputs cannot
supply missing inter-lane coupling. Use a coupled section for crosstalk.

## Sizing and accuracy

The input range is 1 to 1024 pairs. Practical limits depend on the section
and sweep. Budget for a dense network with samples × (4N)² complex entries.
At the five-million-entry limit, 32 pairs fit 305 samples. Uniform bundles
also require at most 250,000 mesh nodes and 16 million node-conductor
combinations. The solver reuses its factorization in batches of eight
excitations. A 3D channel cutout accepts at most 16 pairs and remains subject
to mesh limits. Start with a short sweep when testing a new board.

Set top-level `mesh_check` to true for bundle or KiCad cross sections with
at least eight cells per height. The comparison uses half the specified
density for the coarse solve. Inspect the worst changes over the band and
repeat at higher density. For hybrid windows use [via convergence](HYBRID.md).
These checks estimate numerical sensitivity. Validate against measurements
with matching port planes and impedances before relying on absolute accuracy.
