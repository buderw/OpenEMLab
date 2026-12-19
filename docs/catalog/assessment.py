"""Editorial crosswalk. Keys are one-based positions in the versioned JSON source lists.
Append new records at the end. Review all groupings and evidence before reordering."""
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent
SOURCES={"H":("HyperLynx","hyperlynx"),"C":("Celsius","celsius"),
         "A":("Ansys","ansys"),"X":("Ansys","extended"),"P":("PyAnsys","pyansys")}

# Same engineering job across products, independent of implementation.
GROUPS="""
H14 C96 A124|Electrical layout rule checking
H24 C105 A189 P15|Parametric sweeps
H32 A8|Stackup definition and editing
H34 C47|Material library
H37 A17|Foil-face-specific roughness
H39 A92|Insertion loss
H42 A72|2D quasi-static transmission-line extraction
H52 A105|DDR command and address analysis
H54 A108|Dynamic memory termination
H57 A128|Eye mask checks
H58 A125|DDR compliance workflows
H60 A110|Power-aware DDR
H69 A114|IBIS-AMI time-domain analysis
H75 A58|3D full-wave layout extraction
H76 A49|Port de-embedding
H77 A140|Network renormalization
H79 A131|Passivity enforcement
H80 A130|Network causality checking
H82 A90|Mixed-mode network conversion
H83 A111 A136|Touchstone interchange
H85 A193 C119|Animated results
H90 A57|Adaptive frequency sampling
H91 A50 C50|Automatic mesh refinement
H94 A12|Chip, package and board assembly
H100 A63|3D quasi-static RLGC extraction
H102 A81|Parasitic SPICE model export
H103 A84 A137|IBIS package interconnect export
H105 C121|Design variant management
H108 A191 P16|Design optimization
H110 A186 P1|Python solver automation
H113 A190 C114 P31|Distributed job management
H114 A141 C1|DC voltage drop
H115 A142 C3|DC current-density analysis
H125 A158|PDN target impedance masks
H128 A154|Capacitor connection inductance extraction
H131 A159|Decoupling optimization
C28 A2|ODB++ import
C29 A1|IPC-2581 import
C36 A11|Rigid-flex stackup regions
C52 A167 A169|Steady-state thermal conduction
C53 A168|Transient thermal solution
C54 A163|Electrothermal feedback to resistance
C58 A175|Electronics cooling CFD
C59 A173|Conjugate heat transfer
C62 A171|Thermal radiation
C63 A172|Solar heat input
C64 A176|Liquid cooling
C78 A179|Thermal resistance network simulation
C79 A181|Thermal management and control
C80 A180|Reduced-order cooling models
C89 A183|Thermomechanical stress
C112 C113 A188|GPU acceleration
C116 A194 P13|Automated engineering reports
X1 X7|Time-domain finite differences
A195 P34|Multiphysics orchestration
"""
# A tested operation is narrower than a product. A limited row records the actual boundary.
# status, evidence module, present behavior and missing scope.
EVIDENCE="""
P29|Tested|boardedit|Create and modify straight copper tracks and vias in a KiCad simulation copy with geometric checks.
P25|Tested|boardedit|Edit drill and individual circular land sizes and remove inner pads by via ID.
P7|Limited|boardedit|Position features through named planar coordinate frames. Add 3D and nested transforms.
A9|Limited|boardedit|Author rectangular coupons, straight signals, foils and dielectric settings. Add arbitrary polygons and material assignments per conductor.
C40|Limited|boardedit|Select endpoints and via centers to measure planar distance and offsets. Add edge snapping and 3D measurement.
H35|Limited|buildup|Plan bonded cores and drill spans to minimize press rounds. Add fabrication-specific process constraints.
H33|Limited|buildup|Transfer a neutral CSV stack with dielectric data to a simulation board or route coupon. Add native vendor formats.
X36|Tested|vibration|Evaluate modal plate vibration, support shock and board stress with attached component masses.
X35|Limited|vibration|Estimate component loads using a prescribed impact pulse and plate response. Add contact dynamics.
X38|Tested|vibration|Reuse named package dimensions, mass and acceleration limits across a board assembly.
C81|Limited|thermobow|Transfer spatial cooling temperatures into a layered strip with die heating and bending. Add twist and two-way coupling.
X26|Tested|rfarray|Load angular scalar power patterns from CSV and interpolate across the azimuth seam.
A30|Limited|rfarray|Sum weighted finite arrays with steering and phase quantization. Add mutual coupling and hybrid fields.
P44|Limited|rfarray|Generate rectangular or explicitly placed arrays and steering weights. Add full antenna geometry and vendor integration.
X25|Limited|rfarray|Compute free-space propagation and single knife-edge diffraction. Add multipath environments.
A52|Tested|rfarray|Evaluate narrowband interference budgets and SINR margins with incoherent interferers.
H92|Limited|cable|Solve 2D electrostatics on conductor boundaries with constant-charge panels. Add accelerated full-wave kernels.
A73|Tested|cable|Extract coupled capacitance, inductance and terminal scattering for parallel round wires over ground.
X11|Limited|cable|Compute NEXT and FEXT between parallel wires with distinct terminations. Add routed harness bundles and shields.
X34|Limited|cable|Assign near and far connector pins to uniform conductors. Add branching, splices and routing.
C104|Limited|automation|Optimize shared design variables across solver models using constrained Gaussian process sampling. Add continuous optimization.
P43|Limited|automation|Train a local surrogate, forecast metrics and verify candidate designs with physical solvers. Add persistent reusable models.
P14|Tested|automation|Capture study events, warnings, exceptions and elapsed time in JSON lines with severity and substring filters.
P36|Limited|automation|Index named run summaries, metrics and warnings in a portable SQLite database. Add shared lifecycle and vendor interfaces.
C122|Tested|automation|Export editable Word tables selected from measurements, deltas and warnings.
H1|Limited|automation|Trigger channel simulations from selected geometry findings and check project limits. Add standards and vendor model stages.
H73|Limited|automation|Set extraction bandwidth and frequency spacing from line profiles. Limit volume mesh pitch by wavelength. Add automatic convergence control.
H46|Limited|automation|Probe plotted waveform samples with two markers and interval statistics. Add triggering and acquisition controls.
A26|Tested|field_systems|Solve constrained 3D edge-element PEC box modes with dielectric inserts. Export electric and magnetic mode shapes.
A37|Tested|field_systems|Combine conducting foil layers into a frequency-dependent one-sided surface impedance. Verify against a homogeneous split slab.
A40|Tested|field_systems|Stamp a parallel RLC surface inside a TEM guide. Check scattering and absorbed power against analytic values.
H96|Limited|field_systems|Embed a passive shunt on a guide cross section. Add arbitrary PCB pad-to-pad placements.
A48|Limited|field_systems|Use an SMD pin to excite the adjacent-plane field solver. Extend to arbitrary return pins and 3D ports.
C51|Limited|field_systems|Mesh axis-aligned fluid and solid blocks with conforming uniform hexahedra. Add fitted CAD surfaces.
A161|Limited|field_systems|Combine frequency-dependent plane fields and package and die networks through terminal impedances. Add 3D inter-block coupling.
H128|Limited|field_systems|Estimate loop inductance from selected layout vias in the shunt model. Add automatic via assignment and return-field extraction.
A156|Limited|field_systems|Plot point spreading resistance and external inductance over plane pairs. Add per-bump maps across full package stacks.
A160|Limited|field_systems|Generate labeled equivalent RLC link schematics including selected capacitors and solved current magnitudes. Add internal block detail.
H70|Limited|field_systems|Reuse serial screen port maps and signaling rates in configurable single-pulse receiver models. Add vendor device libraries.
A117|Tested|field_systems|Estimate NRZ and Gray PAM4 error rates from a filtered pulse, discrete ISI, Gaussian noise and jitter.
C66|Limited|field_systems|Connect a scalar duct resistance to a 3D Stokes volume with time-dependent heat sources. Add branched duct networks.
A153|Tested|board_systems|Solve a distributed two-rail die RC grid with unequal directional segment resistances, multiple bumps and current histories.
C21|Limited|board_systems|Assign cell currents from CSV to weighted supply and return pin pairs. Add native BPA parsing.
C56|Limited|board_systems|Iterate connected board copper loss and resistance with a shared plate and airflow solution. Resolve temperature within each board next.
A157|Limited|board_systems|Export passive die RC and driven PWL switching SPICE decks. Add CPM import and external simulation validation.
H50|Limited|board_systems|Check bank commands, refresh, registered delay and bus turnarounds with user timing limits. Add generation-specific standards tables and LPDDR.
H64|Limited|board_systems|Select PCIe and Ethernet line-rate and modulation presets. Add protocol-specific tests and additional families.
H65|Tested|board_systems|Override rate and encoding or define a custom NRZ or PAM4 profile with measurement bands and bidirectional limits.
C58|Limited|field_systems|Solve volumetric creeping flow around solid components. Add inertia and turbulence for higher flow rates.
C60|Limited|board_systems|Iterate buoyancy and heat transport in a vertical open gap. Add arbitrary orientations and closed recirculation.
C87|Limited|board_systems|Return plate temperatures at named source cells. Add back-annotation to RF layout coordinates and device models.
X40|Limited|board_systems|Recover named X2 traces, flashes and regions with clear polarity from ordered copper files. Supply the material stack and outline separately.
C57|Limited|mission|Connect explicit chip loads and package and board thermal cells to a rail model. Add distributed chip-grid coupling.
C55|Limited|mission|Iterate branch power and temperature-dependent resistance at each thermal step. Add transient current-density fields.
A166|Tested|package|Compute thermal links with homogenized bump arrays and explicit wire conductance.
H94|Limited|package|Assemble stacked dies, interconnections and board cells for conduction. Add electrical layout merging.
C25|Limited|package|Include thermal wires and die attach. Add electrical parasitics for these interconnects.
C44|Tested|package|Define regular bump arrays with pitch, origin, diameter and material.
C42|Tested|package|Construct a compact layered die assembly from rectangular cells.
X39|Tested|package|Estimate tile and assembly masses from material density and occupied volume.
A165|Tested|package|Estimate in-plane and through-thickness conductivity from local copper coverage.
A182|Tested|package|Calculate package thermal transfer under prescribed boundaries by unit-power excitation.
C77|Tested|package|Reduce tiled stack geometry to a reusable thermal resistance and capacitance network.
X24|Tested|filters|Match real source and load resistances at a specified frequency with an L network.
X23|Tested|filters|Generate digital low-pass second-order sections and evaluate their response.
X22|Tested|filters|Design a switched-capacitor low-pass section and compute discrete charge-sharing response.
X21|Tested|filters|Generate active low-pass stages with finite amplifier bandwidth.
X19|Tested|filters|Synthesize passive lumped Butterworth low-pass networks and export SPICE.
C22|Limited|poweraware|Accept periodic piecewise-linear sink currents in a lumped network. Add transient spatial extraction.
H87|Limited|poweraware|Resolve switching current and supply voltage spectra. Add spatial emissions.
H99|Limited|poweraware|Solve switching loads and couple rail disturbances into sampled signal voltages. Add bidirectional signal and PDN extraction.
H60|Tested|poweraware|Apply shared supply and return voltage disturbances to switching data paths with prescribed charge and linear signal channels.
C88|Limited|rfheat|Update coupon conductivity and S parameters from predicted temperature. Add active device gain and compression models.
C86|Limited|rfheat|Transfer RF field losses into thermal nodes. Add external harmonic-balance loss exchange.
H37|Tested|rfheat|Set distinct trace top, underside and wall roughness and separate reference surfaces in uniform pairs. Routed sheets support top and bottom.
A174|Limited|cooling|Use laminar and turbulent duct friction laws. Add spatial flow and turbulence models.
A177|Tested|cooling|Resolve separate fluid circuits coupled through a heat exchanger.
C71|Tested|cooling|Compare rated and reduced fan and pump speed operating points.
C70|Tested|cooling|Balance two fluid circuits through a counterflow heat exchanger.
C69|Tested|cooling|Compute Reynolds-dependent resistance and perforated grille losses.
C68|Tested|cooling|Account for local loss coefficients and distributed pipe friction.
C67|Tested|cooling|Report flow, speed, temperature and pressure loss by path.
C61|Tested|cooling|Solve a steady fan and duct operating point.
A132|Limited|macromodel|Refit as a stable proper state-space realization. Add explicit delay-constrained causality correction.
A112|Tested|macromodel|Replay four-port state matrices with linearly interpolated incident waves.
A98|Tested|macromodel|Export a fitted Touchstone network as a SPICE subcircuit. External simulation correlation is pending.
A97|Tested|macromodel|Fit a stable four-port rational network and quantify complex approximation error.
A109|Limited|ibis|Sweep min, typical and max columns in the supported IBIS subset. Add device-specific fast and slow sets.
A106|Limited|ibis|Nonlinear static driver I/V with explicit slew and a lumped RC load. Add receiver, package, clamp and channel coupling.
A107|Limited|ibis|Resolve selected component SMD pad numbers to the IBIS pin table. Add automatic component discovery.
H62|Limited|receiver|Native hard-decision equalization with bounded taps. Add DDR5 IBIS-AMI integration.
H67|Tested|receiver|Select decision-feedback taps and sample phase and verify error count and margin on a longer pattern.
H58|Limited|memory|Compare per-group margins against supplied budgets. No standard-derived conformance suite.
H51|Limited|memory|Edit source, termination and timing budgets in study settings. Add reusable device timing cards.
H54|Tested|memory|Select termination by read and write state. No intra-burst switching.
H53|Tested|memory|Search bounded read sampling and write-leveling corrections per rank.
H52|Tested|memory|Check separately terminated clock and command paths in 1T or 2T modes.
C28|Limited|odb|Positive planar ODB++ copper with EDA net mapping. Add drill, component and panel support.
H3|Limited|layout|Read KiCad, restricted IPC and ODB layouts, and selected Allegro route exports. Verify on production jobs.
C29|Limited|ipc|Import IPC-2581C explicit lands, pins, curved tracks and circular drill spans. Add package-derived lands and negative layers.
A195|Limited|reliability|Feed a transient package thermal profile into damage and strain models. Add general solver exchange.
C91|Limited|reliability|Transfer lumped temperatures to a strip stress calculation. Add coupled electrical and structural fields.
C92|Limited|reliability|Apply time histories to a quasistatic laminate strip. Add dynamic structural response.
C90|Limited|reliability|Estimate bow for a free strip. Add two-dimensional warpage.
C89|Limited|reliability|Solve bonded strip thermal stress. Add full board and package elasticity.
A184|Limited|reliability|Screen scalar shear mismatch. Add multiaxial joint mechanics.
X37|Tested|reliability|Accumulate calibrated cyclic damage over repeated thermal histories.
A149|Tested|reliability|Estimate electromigration life from calibrated Black parameters and supplied histories.
A28|Limited|fdtd|Pad a one-dimensional domain with air. Add automatic 3D exterior regions.
H85|Tested|fdtd|Play back spatial field snapshots through time in the offline report.
X10|Tested|fdtd|Model zero-thickness resistive sheets in a 1D propagation study.
X9|Tested|fdtd|Calculate normal-incidence shielding through multiple planar layers.
A44|Tested|fdtd|Apply first-order radiation boundaries at the ends of a 1D domain.
A25|Tested|fdtd|Solve time-domain electric and magnetic fields driven by a Gaussian pulse.
X1|Tested|fdtd|Advance electromagnetic waves on a one-dimensional staggered grid.
C115|Limited|campaign|Reuse completed channel solves across interrupted batches. Add within-solver iteration checkpoints.
H72|Limited|campaign|Reuse identical cutouts and channel inputs. Add automatic detection of repeated substructures.
P22|Tested|campaign|Inspect mesh size, run time, input signature and cache use by study.
H112|Tested|campaign|Run two independent channel solves concurrently on local threads.
H47|Tested|campaign|Evaluate groups of explicit routed or imported differential channels.
H105|Tested|campaign|Use named channel settings and inherited overrides with CSV parent and parameter export.
A69|Tested|planes|Assign magnitudes and phases to simultaneous current drives for the plane field solve.
A151|Tested|planes|Extract driving and transfer impedances on adjacent copper pours over frequency.
A150|Tested|planes|Map complex plane voltage and sheet current under specified AC drives.
A148|Tested|planes|Calculate bare cavity eigenfrequencies and spatial voltage modes.
H130|Tested|planes|Compute distributed loop inductance using the nodal plane stiffness and layer spacing.
H129|Tested|planes|Extract distributed parallel-plate capacitance over actual KiCad overlap and dielectric plies.
H127|Limited|planes|Mesh overlap of two adjacent planes with positioned shunts. Add vias and fanout.
H63|Limited|eye|Use distinct rise and fall times in a statistical eye. Add calibrated DDR5 device behavior.
A116|Tested|eye|Compute a phase and threshold BER map, target contour and bathtub curve.
A115|Tested|eye|Estimate decision errors over a finite bit pattern with independent Gaussian jitter and noise.
H57|Tested|eye|Check a user-specified rectangular eye mask including time and voltage clearance.
A7|Tested|circuit|Load passive values from a supported SPICE deck.
A122|Tested|circuit|Propagate thermal and biased diode shot noise to an output.
A120|Tested|circuit|Linearize about a DC operating point for AC response.
A119|Tested|circuit|Integrate lumped circuits with PWL sources and solved initial conditions.
A118|Tested|circuit|Solve a DC operating point including a Shockley diode.
H21|Tested|circuit|Solve a restricted SPICE device set in time and frequency domains.
C101|Limited|schematic|Reuse inline electrical component definitions. Add project-wide thermal and power models.
P21|Limited|schematic|Configure explicit component maps and connections. Add schematic CAD API integration.
H13|Limited|schematic|Follow internal links to path diagrams. Add editor navigation.
H5|Limited|schematic|Look up user-supplied local part models. Add curated manufacturer datasets.
H12|Tested|schematic|Check required external shunts and specified operating values against device ratings.
H11|Tested|schematic|Compare supplied device functions against pin maps.
H10|Tested|schematic|Verify ordered bit and differential connections.
H9|Tested|schematic|Check logic driver levels against attached input thresholds.
H8|Tested|schematic|Resolve explicit connector mating across boards.
H7|Tested|schematic|Trace extended paths through supported passives and switches.
H6|Tested|schematic|Validate driver, receiver, supply and required pin connectivity in an explicit netlist.
C98|Limited|rules|Estimate resistive bottlenecks on narrow tracks. Add pours and topology.
A83|Limited|rules|Find parallel trace exposure. Add extracted coupling coefficients.
H20|Limited|rules|Highlight findings within the generated layout. Add external editor navigation.
H16|Limited|rules|Check nearby return via span and distance. Add electrical reference change analysis.
H14|Limited|rules|Apply selected layout rules. Add post-simulation and multi-domain electrical checks.
A101|Tested|rules|Identify DQ, DQS, CK and CA roles by naming heuristics.
P27|Tested|rules|Classify layout nets with user-supplied name patterns.
H18|Tested|rules|Define Python board checks and run them alongside parameterized geometric rules.
H17|Tested|rules|Locate geometric violations in board coordinates and report measured shortfalls.
C95|Tested|heatnet|Check thermal node limits. The rails study also checks branch and voltage limits.
A170|Tested|cooling|Evaluate wall and fluid temperatures with specified conductances and solved flow.
C64|Tested|cooling|Solve a compact pumped circuit for flow and heat rejection with supplied thermal conductance.
C80|Tested|heatnet|Reuse compact cold-plate UA models with changing inlet, power and flow.
A178|Tested|heatnet|Balance thermoelectric heat pumping, Joule loss and conduction with fixed module coefficients.
C84|Limited|heatnet|Rank candidate nodes by predicted peak. Add placement and access constraints.
C83|Tested|heatnet|Evaluate switched power and thermal limits across voltage and frequency modes.
C63|Tested|heatnet|Apply incident solar power with projected area and absorptance.
C62|Tested|heatnet|Account for nonlinear surface radiation to large uniform surroundings.
C72|Tested|heatnet|Record controller error, temperatures, output fractions and residuals.
C79|Tested|heatnet|Throttle electrical demand using a proportional temperature controller.
C75|Tested|heatnet|Schedule mode-specific power and duration on named thermal nodes.
C78|Tested|heatnet|Solve supplied compact thermal resistance and capacitance networks.
C12|Limited|rails|Show directed current paths between named nodes. Add a hierarchical topology editor.
C10|Tested|rails|Find per-sink minimum voltage by constrained linear programming over current ranges.
A144|Tested|rails|Resolve nominal loss and currents for resistors, inductor DC resistance, bond wires and regulators.
C8|Tested|rails|Export equivalent resistors and controlled regulator sources as an operating-point deck.
C20|Tested|rails|Convert rated power and resistance to a current ceiling.
C23|Tested|rails|Interpolate a supplied temperature versus resistance table.
C15|Tested|rails|Rank candidate sense pairs by feasibility and target error.
C19|Tested|rails|Separate source-to-sense and sense-to-sink voltage differences.
H120|Tested|rails|Use differential sense nodes and droop in the regulator equation.
C16|Tested|rails|Impose phase current-sharing weights and solve current distribution and voltage compliance requirements.
H119|Tested|rails|Drive IC loads from phase groups with proportional current constraints.
C5|Tested|rails|Solve multiple explicit supply and return networks in one study.
C45|Limited|ipc|Export IPC planar layer stacks as CSV. Add full 3D IC assembly export.
H36|Limited|materials|Check ply minima, width, spacing and trace aspect ratio. Add full manufacturing stack rules.
H34|Tested|materials|Assign reusable project dielectric records to plies by name. Example values are synthetic.
A20|Limited|materials|Interpolate permittivity and loss tangent. Add tabulated magnetic properties.
A21|Tested|materials|Evaluate positive multi-pole Debye dielectric relaxation per ply.
H80|Limited|condition|Plot a windowed impulse and quantify wrapped negative-time energy. Add broadband causality verification.
H79|Tested|macromodel|Check and enforce passivity of supported rational four-port fits.
A91|Tested|condition|Smooth complex network entries over a chosen uniform frequency window.
H78|Limited|bankio|Partition mapped groups of four ports from larger matrices with matched loads. Add arbitrary-size partitions.
A96|Tested|condition|Browse a frequency-indexed S-magnitude heatmap with per-port reflection statistics.
A93|Tested|condition|Inspect all four single-ended return losses and differential reflection at both ends.
P19|Tested|experiment|Convert compatible engineering units in study parameters and reject dimension mismatches.
P18|Tested|experiment|Read CSV columns into numeric solver inputs with per-cell unit conversion.
P17|Limited|experiment|Vary named numeric paths. Add persistent project variables and expressions.
H122|Tested|experiment|Sweep source, load or branch settings in an explicit multi-rail study.
C110|Limited|experiment|Run sequential CSV load cases. Add per-case rating enforcement in board extraction.
H25|Tested|experiment|Evaluate corners and sampled pass rates under explicit bounds. No production guarantee.
H109|Limited|experiment|Fit and plot quadratic predictions along evaluated cases. Add interactive multidimensional surfaces.
H108|Limited|experiment|Select the best feasible sampled case. Add iterative multiobjective optimization.
C108|Tested|experiment|Minimize a caller-supplied Python function over feasible samples.
C106|Tested|experiment|Estimate response spread from seeded independent Gaussian or uniform draws.
C54|Tested|thermal|Iterate steady DC heating and local temperature-dependent resistivity on copper tetrahedra.
H133|Limited|pdn|Export every population and compare best attainable sampled impedance by budget. Add linked per-candidate reports.
H132|Limited|pdn|Compare cost, allowed sites, count and impedance. Add layout-aware routing area constraints.
H131|Tested|pdn|Enumerate bounded component and site choices with explicit mounting parasitics, costs and sampled port limits.
H91|Limited|compare|Automatically tighten lateral cutout pitch using successive network differences. Add local error estimation and adaptive volume refinement.
H24|Tested|experiment|Evaluate Cartesian grids with nested variables and export every case and metric.
H4|Limited|cutout|User-selected PCB windows only. Add incremental checks on unfinished layouts.
H15|Limited|rules|Test projected track and arc coverage over filled reference copper. Add return continuity validation.
H29|Limited|channels|Sample probes and computed waveforms. Add interactive expressions and multi-cursor math.
H31|Limited|channels|Python measurement functions. No Tcl or waveform database scripting.
H32|Limited|materials|Edit layer values through JSON and the form. Add graphical reordering, materials library and manufacturing constraints.
H38|Tested|synthesis|Find the width for a nominal differential impedance at fixed gap and bounded width.
H39|Tested|channels|Compute differential insertion loss versus frequency and at Nyquist.
H40|Limited|rfheat|Integrate dielectric and conductor power and compare with smooth metal. Add independent DC and incremental skin loss terms.
H42|Tested|pair|Solve odd and even fields in an edge-coupled line cross-section.
H43|Limited|cascade|Compare explicit channel chains. Add branching topologies and nonlinear drivers.
H44|Limited|channels|Periodic NRZ eye envelopes only. Add absolute receiver limits and ringing metrics.
H45|Limited|channels|Reflections and selected linear aggressors. Add automatic aggressor selection and multi-net coupling.
H48|Limited|audit|User-named point-to-point lane tracing. Add automatic DDR topology and aggressor discovery.
H49|Limited|memory|Check data, strobe, clock and command budgets by rank. Add status and full scheduling.
H55|Tested|training|Optimize bounded, quantized strobe and per-bit tap adjustments in a linear sampling model.
H56|Tested|channels|Measure eye envelopes and threshold crossing times for the linear channel model.
H66|Limited|channels|User frequency masks only. Add protocol-specific test points and conformance suites.
H71|Tested|cascade|Cascade four-port models, including reflected waves and ordered legs.
H75|Limited|layout|Extract four or 32 ports on bounded 3D windows with via walls. Add calibrated ports and mesh qualification.
H76|Tested|compare|Remove one or both characterized four-port fixtures, including their reflections. No extraction of fixture models from standards.
H77|Tested|cascade|Renormalize to a common real single-ended port impedance.
H81|Tested|cutout|Export complex S, Y and Z matrices with named ports. Singular points are explicitly marked.
H82|Tested|channels|Transform a four-port channel and calculate differential, common and conversion terms.
H83|Tested|touchstone|Select a four-port from single-ended Touchstone 1 or 2 and export the reduced channel. Python writes full version 2 matrices with fixed real references.
H86|Limited|cutout|Export one electric near-field solution. Add calibrated radiation and far-field transforms.
H89|Tested|materials|Frequency-dependent surface impedance and wideband dielectric response.
H90|Tested|adaptive|Select direct PEC samples with held-out matrix checks and interpolate complex scattering responses. Narrow resonances require independent checks.
H98|Limited|portfield|Partition a parallel eight-pair bank into uniform lines and localized 3D via windows. Add general route graph decomposition.
H93|Limited|layout|Infer unique adjacent returns at both boundaries and select DC pins. Add pin grouping.
H97|Limited|portfield|Model retained lands, backdrilled walls and stub lengths. Add convergence qualification and finite plating.
H101|Limited|pair|Per-mode frequency data in JSON. Add general coupled matrix and interchange formats.
H104|Limited|layout|Draw rectangular full-wave windows in a copper viewer. Add geometry editing.
H106|Limited|workbench|Shared study runner and reports. Add a linked project model across all solvers.
H107|Limited|pair3d|Uniform pair templates and cutout inputs. Add parameterized breakout and package libraries.
H110|Tested|workbench|Invoke solvers and generate studies through Python.
H114|Tested|dc|Calculate load voltage and loss including the return conductor.
H115|Tested|solid|Compute volumetric current density and planar DC current distributions.
H116|Limited|solid|Calculate individual barrel currents. Add ratings, derating and violations.
H117|Limited|solid|Interactive sheet and volume views. Add configurable scales and synchronized layers.
H118|Limited|dc|Voltage and drop at loads. Add per-load tolerance thresholds and linked field violations.
H123|Limited|pdn|Frequency sweeps over explicit lumped networks. Add extraction at physical pin groups.
H124|Tested|pdn|Locate sampled impedance peaks and minima.
H125|Tested|pdn|Check per-port constant and frequency-dependent impedance targets on the sampled grid.
H126|Tested|pdn|Model capacitance, ESR, ESL and parallel populations.
C2|Tested|solid|Solve finite copper volumes and annular via barrels with tetrahedra.
C4|Tested|dc|Multiple constant-current loads on one supply and return.
C6|Tested|solid|Calculate power and return loop resistance from terminal voltage and current.
C7|Tested|multiphysics|Measure open-circuit terminal resistances within each rail of a reduced PCB assembly.
C9|Tested|multiphysics|Connect independently meshed PCB supply and return pin groups with DC links and solve the combined assembly.
C11|Limited|multiphysics|Scale fixed loads proportionally at a shared source current ceiling. Add nonlinear source foldback and independent limits.
H102|Limited|multiphysics|Export a reusable passive multi-board resistance subcircuit. Add distributed board inductance and capacitance.
A155|Limited|multiphysics|Import passive complex impedance CSV data and inspect magnitude and phase. Add vendor library management.
H41|Limited|multiphysics|Sweep differential skew across periodic yarn bands and angles. Add woven 2D patterns and finite trace footprints.
H28|Limited|multiphysics|Compare multiple transient CSV runs. Add automatic file refresh and simulator databases.
H30|Tested|multiphysics|Check waveform peak error against absolute limits on merged time grids and report integrated RMS error.
H59|Tested|multiphysics|Match planned and routed command, read and write margins per rank, lane and signal.
H84|Limited|multiphysics|Auto-refresh port and mesh error plots after each solve. Add iteration-level field residuals.
H74|Limited|board_workflows|Partition selected routed pairs into uniform and local windows for stitching. Add automatic return-path adequacy checks.
C59|Limited|field_systems|Solve conjugate solid and fluid energy transport with prescribed pressure and steady 3D creeping flow. Add temperature feedback into momentum.
C82|Limited|multiphysics|Optimize one movable heat source across candidate plate cells. Add multiple die footprints and placement rules.
C93|Limited|multiphysics|Track stress and bow through sequential bonding and temperature steps on a free uniform plate. Add nonuniform assemblies.
C100|Tested|multiphysics|Split outlet mass flow above and at or below a temperature threshold.
C13|Limited|pdn|Evaluate a supplied lumped source and capacitor network. Add integrated pre-layout power planning.
C24|Tested|solid|Retain copper voids, drilled clearances and plated barrels.
C26|Tested|laminate|Retain copper and plated via geometry in a conforming electrical and thermal board mesh.
C52|Tested|thermal|Solve steady three-dimensional heat conduction on tetrahedral copper volumes.
C53|Tested|heatnet|Integrate changing package loads and temperature with backward Euler.
C73|Tested|thermal_links|Assign per-face cooling coefficients and bulk local film and air temperatures from rectangular zone tables.
C74|Limited|thermal_links|Import rectangular CFD boundary exports as CSV on board surfaces. Add unstructured 3D IC field mapping.
C76|Tested|thermal_links|Convert rectangular heat flux maps into weighted FEM terminals and export node sets and per-source temperatures.
C65|Limited|thermal_links|Connect compact shared plate-fin sinks and cold plates to junctions through TIM paths. Add enclosure geometry and heat pipes.
C30|Limited|board|Read selected KiCad geometry. Add other native layout interfaces and write-back.
C39|Limited|coverage|Isolate a mesh region. Add interactive model-object selection and placement previews.
C99|Limited|coverage|Detect shorts, missing data and volume mismatches. Add component collision and thermal setup diagnostics.
C107|Limited|materials|Compare roughness and mesh variants. Add parameter ranking and formal sensitivities.
C116|Limited|workbench|Generate HTML, CSV and optional headless PDF. Add user templates and comparisons across arbitrary runs.
C117|Tested|solid|Inspect separate power and return regions in a DC result.
C118|Limited|solid|Rotate and inspect conductor surfaces. Add assembled-board and thermal field rendering.
C120|Limited|solid|Color scale and probes. Add editable intervals and attached extrema markers.
A10|Limited|materials|Assign dielectric plies and separate trace and plane properties. Add arbitrary metals per layer.
A15|Limited|solid|Model plated vias. Add solder-ball geometry.
A16|Tested|materials|Include frequency-dependent roughness using fitted foil parameters.
A19|Tested|materials|Use a complex single-population Huray correction.
A22|Tested|materials|Evaluate wideband dielectric response from the supplied reference data.
A23|Limited|channels|One TEM guide verification case. Add numerical multimode wave ports.
A24|Limited|cutout|Four single-ended terminal feeds. Add general multiconductor terminal definitions.
A35|Tested|channels|Use perfect electric and magnetic boundaries in guide experiments.
A36|Tested|pair3d|Apply thick-conductor surface impedance to a finite-thickness pair coupon.
A42|Tested|pair|Use even and odd symmetry to halve the cross-section domain.
A46|Limited|channels|Analytic TEM profile only. Add cross-sectional modal eigenproblems.
A47|Limited|cutout|Vertical sheet feeds to adjacent reference planes. Add arbitrary feed geometry and calibration.
A55|Limited|cutout|Manual extraction and network cascade. Add bidirectional embedding in a complete board.
A56|Tested|pair3d|Solve discrete positive frequency samples.
A60|Limited|cutout|Electric field in a closed window. Add open-region calibrated near-field scans.
A65|Tested|materials|Use analytical skin resistance in the conductor model.
A66|Limited|pair|Static surface weighting only. Add frequency-dependent proximity currents.
A67|Tested|materials|Evaluate loss tangent by dielectric ply.
A68|Tested|pair3d|Model conductor dissipation through lossy surface conditions.
A74|Tested|bundle|Nominal lossless characteristic impedance matrix for uniform coupled pairs. Check Z C Z = L.
A75|Tested|pair|Extract differential and common impedances from coupled potentials.
A76|Tested|channels|Measure propagation delay and frequency-dependent group delay.
A77|Tested|pair|Compute propagation constant and attenuation per unit length.
A78|Tested|pair|Compare loaded and vacuum capacitance to compute effective permittivity.
A79|Tested|osfp|Differential NEXT for seven aggressors per victim with matched ports and power sums.
A80|Tested|osfp|Differential FEXT and power sums from coupled eight-lane networks.
A82|Limited|stackup|One selected straight section. Add board-wide impedance and discontinuity scans.
A85|Limited|channels|Filtered linear channels only. Add W-elements and buffer models.
A86|Limited|tdr|Compute TDR from specified ports. Add automatic layout test setup.
A88|Tested|bankio|Insert mapped multiport sections between two equal port banks with feedback and matched unused ports.
A89|Tested|channels|Map polarity and reference of a differential port pair.
A94|Tested|cutout|Export port-level complex S, Y and Z versus frequency.
A95|Tested|compare|Compare complex mixed-mode matrix errors and plot selected channel traces at matching frequencies.
A99|Tested|channels|Generate periodic maximal-length NRZ sequences.
A100|Tested|poweraware|Specify individual PRBS seeds or deterministic patterns by data bit.
A102|Limited|memory|Set transfer speed and clock and command ratios. Add memory-generation profiles.
A103|Tested|audit|Associate named DQ conductors with one DQS pair and report skew.
A104|Tested|memory|Swap controller and memory roles with direction-specific source, termination and channel traversal.
A113|Tested|channels|Generate linear receive eyes and worst-case high and low envelopes over one pattern.
A129|Tested|channels|Check insertion and both return losses against frequency-dependent limits.
A133|Tested|dc|Reject invalid contacts and disconnected loads. Check power and current balance.
A135|Tested|channels|Check the sampled singular-value passivity bound.
A138|Tested|tdr|Compute differential reflected step and apparent impedance.
A139|Limited|tdr|Finite-rise step responses. Add impulse excitation and output.
A143|Tested|solid|Integrate vertical current through plated vias.
A145|Limited|dc|Explicit sinks and electrode regions. Add automatic pin-current allocation.
A146|Tested|dc|Collapse defined contact regions to equipotential terminals.
A147|Tested|solid|Include series contact resistance and its dissipated power.
A152|Limited|pdn|Explicit die, package and regulator RLC branches. Add physical extraction.
A162|Tested|thermal|Transfer per-element DC dissipation to the same copper mesh for heat conduction.
A164|Limited|thermal|Rebuild board and laminate geometry from KiCad or imported IPC artwork. Add incremental layout synchronization.
A192|Tested|workbench|Export interactive plots and summary statistics.
P3|Tested|materials|Provide dielectric and conductor settings from Python.
P4|Tested|materials|Supply ordered dielectric layers through the Python API.
P5|Limited|pair|Parameterized transmission-line sections. Add general 2D CAD primitives.
P6|Limited|pair3d|Scripted pair and guide geometry. Add general solid operations.
P8|Limited|cutout|Assign feed and reference locations. Add named boundary objects.
P9|Limited|compare|Control pitch and subdivisions and add rectangular local refinements. Add per-object mesh constraints.
P10|Tested|workbench|Pass complete study dictionaries from Python.
P11|Tested|pair|Define frequency grids programmatically.
P12|Tested|channels|Calculate derived network properties in Python.
P20|Limited|workbench|Reuse sample configurations. Add named versioned templates.
P23|Tested|workbench|Reproduce a study with JSON, input hashes and fixed dependencies.
P42|Limited|redhawk|Drive optional PySeascape design and impact queries and compare instance voltages. Live vendor integration and Totem-SC outstanding.
P41|Limited|sherlock|Drive selected reliability analyses through a caller-owned PySherlock client. Offline contract tests only.
A187|Limited|cloudbatch|Submit staged parameter workers through an AWS Batch client. No live service validation.
P37|Limited|prism|Export volume and exterior surface meshes with fields for other tools. No PyPrimeMesh session.
C112|Limited|linear|Use optional CUDA sparse solves on two wave sweep engines with host residual checks. Other solvers remain on CPU.
C103|Limited|defgrid|Compute DC drop from exported DEF special-net stripes. Add direct IC editor sessions and multiple layers.
P40|Limited|granta|Map point attributes from a Granta MI session to material inputs. Live record retrieval unverified.
P30|Limited|edbbridge|Configure a PyEDB gRPC endpoint and inspect staged design nets. Live endpoint unverified.
P33|Limited|instances|Attach to or provision solver instances with a supplied PyPIM client. Contract tested offline.
A53|Limited|planarwave|Extract a two-aperture planar wave network from copper overlap. Add radiation, vertical modes and vias.
A64|Limited|multipole|Use multipole and local expansions for a sphere monopole system. Add higher-order surface bases.
A31|Limited|touchcell|Couple electrostatic FEM to a nonlocal exterior boundary integral for a flat strip. Add arbitrary boundaries.
A29|Limited|prism|Merge conformal tiled prism meshes by matching nodes. Add nonmatching interfaces.
H88|Limited|planarwave|Superpose current, voltage and guided incident field drives. Add free-space incident illumination.
X2|Tested|particle|Integrate three-dimensional nonrelativistic trajectories in prescribed or sampled fields.
A59|Limited|prism|Solve DC and heat on triangular prism elements with full-face terminals. Add AC package extraction.
A70|Limited|touchcell|Compare touched and bare electrode capacitance for mirror-periodic strips. Add finite pads.
A6|Limited|edbbridge|Stage an AEDB project and request an inventory or IPC transfer via optional PyEDB. Vendor execution unverified.
C31|Limited|edbbridge|Pass a staged Allegro BRD to the optional PyEDB translator. No native decoder or live validation.
C33|Limited|mcad|Sew supported IGES surfaces into one thermal solid. Add multi-body assemblies.
C41|Limited|codesign|Edit and undo rail geometry interactively from Python with automatic DC reruns. Add arbitrary routed geometry.
A5|Limited|pads|Convert straight PADS ASCII routes with supplied stackup. Add placement, vias and planes.
C49|Limited|mcad|Grade tetrahedron size around selected regions of a CAD solid. Add assembly-wide adaptive refinement.
C34|Limited|mcad|Use an active SOLIDWORKS part via optional STEP export. Live COM unverified. No native binary decoder.
C32|Limited|mcad|Import one watertight STEP solid into a thermal mesh. Add editable mechanical assemblies.
A13|Limited|thermalblock|Export and reload terminal thermal behavior while omitting internal solids. Add full-wave component models.
H26|Limited|codesign|Generate a rail layout and loaded circuit from common terminals. Add general schematic routing.
H61|Limited|ami|Supply synthetic controller, DRAM and register FIR presets. Add calibrated DDR5 device behavior.
A123|Limited|hspice|Generate and explicitly submit HSPICE batch decks from a supported circuit. Licensed execution unverified.
H103|Limited|ibispkg|Write ordered package RLC matrices from pin paths. Independent IBIS importer validation outstanding.
H69|Limited|ami|Stream dual TX and RX models through one NRZ channel. Native callbacks tested with fixtures only.
H68|Limited|ami|Analyze Init responses using a sampled NRZ statistical receiver. Add full parameter parsing and jitter.
C85|Limited|prism|Resolve powered die patches and conducting via regions in a layered thermal mesh. Add transistor and bridge models.
A126|Limited|linkmargin|Check both USB-C path orientations at selected rates against user limits. Add normative compliance testing.
C27|Limited|assembly3d|Place rectangular component bodies from KiCad footprints and Fab rectangles. Add nonrectangular parts.
C35|Limited|assembly3d|Combine a populated PCB with mechanical blocks and solve conduction. Add imported mechanical solids.
C37|Limited|assembly3d|Resize and move body solids and detect overlaps. Add sketch and Boolean operations.
C48|Limited|assembly3d|Apply pitch limits per component. Refinement planes currently extend across adjacent solids.
A14|Limited|assembly3d|Fit tetrahedra to axis-aligned solid faces. Add curved and arbitrary outlines.
X3|Tested|charging|Integrate a coupled charge and leakage network and audit balance at each node.
X4|Limited|charging|Accumulate charge on surface and internal capacitor nodes. Add spatial transport.
X5|Limited|charging|Switch air paths at supplied thresholds with hysteresis. Add plasma and chemistry models.
X6|Limited|charging|Latch a resistive breakdown path through solid insulation. Add arc channel growth.
A185|Limited|charging|Use a thermal summary to adjust insulation stress margins. Add lifetime and field concentration models.
A51|Limited|rfscene|Model antenna orientation and panel blockage. Add installed full-wave patterns.
A34|Limited|rfscene|Include one coherent specular reflection per panel. Add general multibounce ray launching.
X27|Limited|rfscene|Evaluate multiple moving transmitter and receiver tracks. Add moving obstructions and polarization.
X28|Tested|rfscene|Generate a synthetic complex channel dataset with endpoint positions, path counts and first arrivals.
P45|Limited|rfscene|Report scalar equivalent density statistics over sampled receivers. Add spatial averaging over surfaces.
H111|Tested|workflow|Run a local Python terminal with a live study session and registered models.
P2|Limited|workflow|Manage local sessions and resume saved run histories. Add live desktop attachment.
P38|Tested|workflow|Register reusable Python analysis callables and link them to built-in studies.
P39|Limited|workflow|Connect model inputs and outputs in ordered parameter sweeps. Add feedback and vendor adapters.
P35|Limited|workflow|Apply reusable numeric filter pipelines to result columns. Add spatial field operators.
H113|Limited|jobqueue|Claim prioritized parameter jobs using a trusted shared directory. Add scheduler submission and recovery.
C111|Limited|jobqueue|Run self-contained studies through local threads or shared-folder workers. Add distributed single-system solves.
P32|Limited|jobqueue|Stage study inputs and collect selected results over shared storage. Add remote file service adapters.
P24|Tested|pdnedit|Build and edit serializable PDN configuration and operation sections from Python.
P28|Limited|pdnedit|Inspect and remove isolated unlocked tracks in simulation copies. Add repair of complex islands.
H121|Limited|pdnedit|Edit fixed rectangular plane fills, traces and vias and repeat DC analysis. Add dynamic repours.
A54|Limited|pdnedit|Partition DC current hotspots into local review windows. Add AC and parasitic error criteria.
X17|Tested|rom|Project extracted passive RC grids onto a low-frequency Krylov basis and compare waveforms.
X33|Limited|rom|Replay reduced RC matrices with external shunt loads. Add FMI and general state-space systems.
X32|Limited|rom|Exchange reduced matrices, waveforms and restart states using MATLAB files. Add synchronized co-simulation.
X14|Limited|electromotor|Integrate a prescribed sinusoidal air-gap field against a rotor winding sheet. Add field feedback.
X15|Limited|electromotor|Couple rotor motion, winding current and back EMF. Add motion of general conductive bodies.
X29|Limited|electromotor|Fit switch on-resistance and temperature slope from I-V data. Add switching and dynamic parameters.
A33|Limited|scatter|Integrate physical optics currents over rectangular PEC facets. Add shadowing and general meshes.
A32|Limited|scatter|Solve a thin-wire electric field integral equation. Add mutual coupling to adjacent facets.
A27|Limited|scatter|Extract projected characteristic currents, weights and significance. Add modal quality factors.
A39|Limited|foil|Solve a graded surface conductivity profile for thick parallel plates. Add arbitrary foil cross sections.
A38|Limited|foil|Transfer complex surface impedance to another parallel-plate model. Add general field boundaries.
A18|Tested|foil|Apply the empirical Groiss frequency correction to a smooth conductor surface.
H95|Limited|package3d|Edit wire, lead, bump and ball dimensions and coordinates. Add joint and clearance checks.
H100|Limited|package3d|Approximate lumped RLGC from three-dimensional package paths over ground. Add coupled field extraction.
H27|Limited|package3d|Insert extracted package sections in split circuit nodes and replay AC. Add automatic board node mapping.
C102|Limited|powerfault|Replay named power-tree changes with stale-value checks and compare DC operating points. Add schematic synchronization.
X31|Limited|powerfault|Trace single supply outages and increased resistance to device impacts. Add protection and redundant feeds.
C36|Limited|flex|Use region-specific layer stacks in a rigid-flex strip mesh. Add area meshes and regional DC extraction.
C94|Limited|flex|Solve finite-rotation planar bending with layer strain. Add three-dimensional nonlinear mechanics.
C109|Limited|heatcontrol|Drive layered thermal grids with a Python PID power-map controller. Add external thermal solver adapters.
X20|Tested|planarfilter|Synthesize a stepped microstrip low-pass layout and export a lossless two-port.
A41|Limited|wavecell|Link transverse faces by oblique Bloch phase in a 2D TE dielectric cell. Add 3D periodic faces.
A43|Limited|wavecell|Absorb outgoing waves with a graded complex stretch in 2D. Add vector PCB cutout PML.
H22|Limited|cosim|Couple sampled ADC, digital PI and PWM to a switched plant. Add HDL and SPICE interchange.
H23|Limited|cosim|Feed switch conduction loss into thermal RC and temperature back into resistance. Add arbitrary coupled domains.
A87|Limited|harmonic|Solve a mapped passive Touchstone network with nonlinear circuit devices at each harmonic. Add live layout updates and buffer models.
A121|Tested|harmonic|Find single-tone periodic steady state for lumped circuits with nonlinear diodes.
X30|Tested|harmonic|Solve small-signal conversion around a periodic state at signed sideband frequencies.
H2|Limited|fabcheck|Export width, via hole and ring rules for KiCad. Add routing classes and cross-tool constraints.
C97|Limited|fabcheck|Calculate per-layer width rules using a legacy IPC-2221 estimate. Add thermal environment and current sharing.
H19|Limited|fabcheck|Author declarative fabrication budgets with per-object margins and match counts. Add general scripting.
A3|Limited|cadbridge|Read GDSII boundaries and references into positive planar layers. Add paths and arrays.
A4|Limited|cadbridge|Import closed straight polylines, circles and blocks from ASCII DXF. Add curves and open paths.
C38|Tested|cadbridge|Filter small mask islands and holes by area and report changed area per layer.
C43|Limited|cadbridge|Place nested planar blocks with transforms. Add multidie assembly objects.
C14|Limited|powerchain|Map regulator tree terminals to supplied resistive branches. Add automatic board extraction.
C17|Limited|powerchain|Import and group multiphase CSV settings. Add native SPD import.
C18|Tested|powerchain|Combine buck and linear stages in a DC regulator tree with efficiency and dropout checks.
A45|Tested|fieldwire|Include infinite PEC image currents for horizontal wires and vertical terminal pins.
A62|Tested|fieldwire|Compute angle and polarization dependent terminal pickup on straight wires above PEC.
X8|Limited|fieldwire|Link coupled air TEM lines to incident and radiated fields. Add radiation feedback.
X13|Limited|fieldwire|Estimate linear cable pickup margins. Add nonlinear protection and enclosure effects.
A61|Limited|fieldwire|Estimate directional far fields of straight wires over ideal ground. Add board current mapping and finite edges.
A71|Limited|busbar|Sweep coupled loop resistance and inductance in laminated bars. Add finite-width fringing and contacts.
X12|Limited|busbar|Rank subsets of parallel returns with ideal end ties. Add arbitrary return networks.
P46|Limited|magnetics|Configure a two-winding gapped core and periodic voltage drive. Add leakage and detailed geometry.
X16|Limited|magnetics|Interpolate reversible nonlinear B-H data with DC flux offset. Add hysteresis and loss.
X18|Limited|magnetics|Export incremental coupled inductors and winding resistances to SPICE. Add bidirectional nonlinear co-simulation.
P26|Limited|cutout|Set feeds and DC sources explicitly. Add arbitrary excitations and pin group objects.
"""
