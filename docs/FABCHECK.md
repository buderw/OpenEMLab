# Fabrication constraints

Run the [synthetic example](../examples/fabcheck.json) from the project root.

```sh
python -m emlab fabcheck examples/fabcheck.json -o runs/fabcheck
```

The example produces one width finding on a short isolated VDD segment. Each selected segment is assigned the full current budget, including disconnected copper. Check connectivity and use a DC study to determine actual branch currents.

## Author and inspect a rule

Start with a KiCad board containing a complete stackup. Provide positive minimum track width, drilled diameter and annular ring in millimeters and a maximum drill aspect ratio. The optional budgets array assigns one current in amperes and temperature rise in degrees Celsius to each selected named net. Use standard copper layer names and simple net names without quotes or wildcards.

For every budget, the solver computes widths for all copper layers, including unrouted layers. It uses the [legacy IPC-2221 equation documented by KiCad](https://docs.kicad.org/master/en/pcb_calculator/pcb_calculator.pdf#page=7). For current I and rise dT, required area in square mils is (I / (k dT^0.44))^(1/0.725). The coefficient is 0.048 outside and 0.024 inside. Divide by foil thickness in mils and convert width to millimeters. The larger of this value and the process floor applies. Minimum dimensions round up to a micrometer. The solver rejects budgets above 35 A externally or 17.5 A internally, rise above 100 C and calculated width above 10 mm.

Inspect width_rules in summary.json for raw estimates, enforced widths and matching track counts. The findings.csv audit lists each check with coordinates, measured value, limit and signed margin. Negative margins fail. Compare hole diameter and radial ring per land against process limits. Drill aspect is full copper surface-to-surface span divided by nominal drill diameter. This check stays local.

## Transfer to KiCad

The generated fabrication.kicad_dru contains global width and via limits followed by net and layer width rules. Merge the rule blocks into the project's custom rules editor with one version header. Review precedence against existing rules and run Check Rule Syntax and DRC as described in the [KiCad PCB Editor manual](https://docs.kicad.org/9.0/en/pcbnew/pcbnew.html). OpenEMLab leaves the source board and project settings unchanged. Automated tests check S-expression structure and calculated dimensions. Native KiCad execution remains unverified.

Scope covers board-level track segments, track arcs and vias with continuous land stacks. Footprint holes, pours, backdrills and process tolerances are outside this check. The historical sizing equation is a screening approximation. Verify temperature, current distribution and fabrication capability separately.
