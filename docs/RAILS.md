# DC power paths and controller sensing

Run `python -m emlab rails examples/rails.json -o runs/rails` from the project root. The [example](../examples/rails.json) supplies two independent domains. The study consumes explicit circuit connections and fixed current loads. Use extracted or measured component resistances to represent a real assembly.

## Enter a domain

Each member of `rails` has a unique name, branches, regulators and loads. Every `nodes` entry is a pair of local terminal names in positive, negative order. Use the string `"0"` as the electrical reference. Return paths can have nonzero resistance. Node labels on separate rails remain independent. Place regulators in one domain to share a return conductor.

* **Branches** accept `r_ohm` or a `table_C_ohm` of increasing [temperature, resistance] pairs with an operating `temperature_C`. The solver interpolates resistance linearly within the table. The optional `kind` is resistor, inductor, bondwire, trace or via. Each uses only its DC resistance. The branch limit is the smaller available value of `max_A` and sqrt(`rating_W` / R). Supply an already derated power rating.
* **Regulators** require a positive `set_V` and a nonempty array of named `phases`. A phase supplies current from its negative terminal to its positive terminal. Set a positive `weight` on each phase for proportional sharing (default 1) and optional `max_A`. Each controller enforces the differential sense voltage equal to `set_V` minus `droop_ohm` times its total output current. Droop defaults to zero. The first phase terminals are the default sense pair.
* **Sense search** enumerates every joint placement in the regulators' `sense_candidates` arrays. Each candidate is a node pair. The search minimizes nominal limit violations first, then the largest relative error against load targets, then summed relative error. Input order breaks ties. Singular and poorly conditioned placements are excluded. Check source voltage headroom independently.
* **Loads** need a fixed nonnegative `current_A` and a positive `target_V`. Optional `min_V` and `max_V` set nominal pass limits. Supply a reporting `regulator` name when multiple regulators exist. That choice sets the sense reference for the voltage breakdown. Current distribution always follows the electrical graph.

## Current-limited stress

Supply `range_A` as [minimum, maximum] on one or more loads. The range must include nominal current. Omitted ranges keep the corresponding loads fixed. At the selected nominal sense placement the solver builds affine maps from sink currents to node voltages, regulator currents and branch currents. A linear program independently minimizes each load voltage subject to the ranges, nonnegative regulator currents, phase ratings and absolute branch limits. Sink voltage thresholds are checked after optimization.

Nominal violations never clip a drive or load. The top-level `violations` counts nominal out-of-range loads, overloaded branches and overloaded or reverse-current regulator groups. Inspect `worst_case` separately for stress minima, associated simultaneous load currents and voltage failures. Infeasible sets produce a warning. A fixed-load analysis skips the optimization.

The core example selects differential sensing at the CPU. Each phase supplies 4 A. The return rises 16 mV. CPU and I/O nominal voltages are 1.092 V and 1.098 V. Under stress the minimum I/O voltage reaches 1.047 V at 3 A CPU and 5 A I/O, below the specified 1.06 V limit. The CPU minimum is 1.088 V. Total nominal passive loss across both domains is 0.473 W.

## Inspect and reuse

The HTML report embeds the directed current paths also saved as `tree.svg`. Match node names within each rail to trace connections. Values in `summary.json` include local node potentials, phase outputs, regulator-to-sense and sense-to-load differences, passive dissipation, load powers and current and energy balance residuals. SVG labels can be shortened. Consult the summary for exact names.

`rails.cir` contains a SPICE operating-point deck with fixed resistors, load currents and controlled sources implementing the selected sense and droop equations. The master phase current drives follower phases through current-controlled sources. Node names are mapped in comments. Sweep the current sources manually to reproduce a stress vector. The deck omits search and ratings. Its syntax and coefficients are regression checked. External simulator correlation is outstanding.

The model assumes ideal controller action with unrestricted voltage compliance and imposed phase balance. It cannot predict switching behavior, control stability, thermal feedback, protection responses or cross-domain interactions omitted from the supplied connections. The solver caps each study at 32 domains, each domain at 256 free nodes, 512 passives, 64 loads, 32 regulators and 128 joint sense placements, and each regulator at 32 phases.
