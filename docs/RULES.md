# KiCad routing checks

Run `python -m emlab rules examples/rules.json -o runs/rules` from the project root. The synthetic [transition board](../examples/transition.kicad_pcb) illustrates deliberately strict thresholds. Expect five clearance findings, four trace sections extending over the reference opening and one excessive parallel exposure. Differential pairs often require close coupling by design. Review these findings against your actual design constraints.

Open `report.html` to select a finding and highlight its net and layer in the embedded copper view. The CSV gives one witness position in KiCad millimetres per finding, the measured quantity, limit and absolute miss. A missing return via produces an empty measurement and miss. The summary JSON records the rules, matched object counts, groups, findings and board hash. Zero eligible objects cause a warning. A zero finding count only applies to the checks and scopes requested.

The importer requires supported, assigned copper with saved filled polygons. It rejects shorts and unsupported features before screening. See [supported boards](BOARD.md). Arc centerlines use the importer chord tolerance. Curved boundaries are polygon approximations. Clearance and length comparisons allow a 1 nm coordinate tolerance.

## Select checks

Start from [rules.json](../examples/rules.json). Each rule has a unique `name`, a `kind` and the required settings below. Optional `net` uses a case-sensitive shell glob. Optional `group` selects a class, and optional `layer` selects a copper layer, subject to the exceptions below. Filters combine by intersection. The selector chooses the primary object. Clearance and parallel checks consider all other nets on the same layer.

| Kind | Settings | Measurement |
|---|---|---|
| width | min_mm | Nominal width of each segment and arc. |
| clearance | min_mm | Minimum edge distance of the merged copper for each distinct net pair and layer. Reports one closest location, including pads, pours and via lands. |
| parallel | gap_mm, max_mm | Overlap length of two parallel straight segments whose edge gap is at most gap_mm. Checks each segment pair separately. No coupling coefficient or crosstalk voltage estimate. |
| neckdown | min_mm, max_mohm | Flags a segment or arc narrower than min_mm if its isolated rectangular copper resistance exceeds max_mohm. Uses 1.724e-8 Ω m and layer thickness. Pours, current sharing, local drill constrictions and temperature are omitted. |
| reference | layer, return_net, plane | Area of the full trace footprint outside the named return copper. Flags each uncovered patch, including intended antipads. Overlapping segment footprints can yield overlapping findings. This does not determine electrical return continuity. |
| stitch | return_net, planes, max_mm | For every selected non-return barrel, measure the nearest return barrel spanning the two named return layers. Omit layer and provide a two-element planes array. Applies also to plated holes. The user chooses relevant transitions and return layers. The proximity rule cannot prove plane connectivity. |

## Group nets

The default classifier uses case-insensitive terminal tokens. Examples include DDR_DQ0, DQS0_P, CK_T, ADDR3 and CA2 in the DQ, DQS, CK and CA groups. It also recognizes GND and selected VDD or VCC names. Review the automatic classes before relying on them. These are naming heuristics without pin or protocol knowledge.

Supply `"groups":{"link":["DP+","DP-"],"feed":["VDD*"]}` to override classifications using case-sensitive patterns. A net matching multiple explicit groups is rejected.

## Python checks

Trusted Python callers may supply additional checks. Each receives the board, a copy of the net classes and a function to emit findings. The JSON study cannot execute Python. Save custom code with the study for reproducibility.

```python
from pathlib import Path
from emlab.rules import solve

def drill_rule(board, groups, emit):
    for via in board.barrels:
        if groups[via.net] == "link" and via.drill < 0.30:
            emit("Small drill", via.net, via.layers[0], via.center,
                 "drill_mm", via.drill, 0.30)

solve({"board": "examples/transition.kicad_pcb", "groups": {"link": ["DP*"]}},
      Path("runs/custom"), checks=[drill_rule])
```

The report highlights violations inside its own SVG view. External KiCad editor navigation and electrical signoff require separate workflows.
