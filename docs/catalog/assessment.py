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
C54|Tested|thermal|Iterate steady DC heating and local temperature-dependent resistivity on copper tetrahedra.
H133|Limited|pdn|Export every population and compare best attainable sampled impedance by budget. Add linked per-candidate reports.
H132|Limited|pdn|Compare cost, allowed sites, count and impedance. Add layout-aware routing area constraints.
H131|Tested|pdn|Enumerate bounded component and site choices with explicit mounting parasitics, costs and sampled port limits.
H91|Limited|compare|Automatically tighten lateral cutout pitch using successive network differences. Add local error estimation and adaptive volume refinement.
H24|Limited|compare|Sweep cutout mesh and air settings and collect error tables. Add general circuit and geometry sweeps.
H4|Limited|cutout|User-selected PCB windows only. Add incremental checks on unfinished layouts.
H15|Limited|stackup|Straight pairs require a continuous adjacent plane. Extend to entire routes and plane split diagnostics.
H29|Limited|channels|Sample probes and computed waveforms. Add interactive expressions and multi-cursor math.
H31|Limited|channels|Python measurement functions. No Tcl or waveform database scripting.
H32|Limited|materials|Edit layer values through JSON and the form. Add graphical reordering, materials library and manufacturing constraints.
H38|Tested|synthesis|Find the width for a nominal differential impedance at fixed gap and bounded width.
H39|Tested|channels|Compute differential insertion loss versus frequency and at Nyquist.
H40|Limited|materials|Compare smooth and rough loss. Add full independent dielectric, copper and radiation accounting.
H42|Tested|pair|Solve odd and even fields in an edge-coupled line cross-section.
H43|Limited|cascade|Compare explicit channel chains. Add branching topologies and nonlinear drivers.
H44|Limited|channels|Periodic NRZ eye envelopes only. Add absolute receiver limits and ringing metrics.
H45|Limited|channels|Reflections and selected linear aggressors. Add automatic aggressor selection and multi-net coupling.
H48|Limited|audit|User-named point-to-point lane tracing. Add automatic DDR topology and aggressor discovery.
H49|Limited|audit|One byte-lane timing budget. Add command, address, clocks, rank state and device timing.
H55|Tested|training|Optimize bounded, quantized strobe and per-bit tap adjustments in a linear sampling model.
H56|Tested|channels|Measure eye envelopes and threshold crossing times for the linear channel model.
H66|Limited|channels|User frequency masks only. Add protocol-specific test points and conformance suites.
H71|Tested|cascade|Cascade four-port models, including reflected waves and ordered legs.
H75|Limited|cutout|Routed windows with bends, vias and optional first-order conductor loss. Add calibrated ports and converged geometry.
H76|Tested|compare|Remove one or both characterized four-port fixtures, including their reflections. No extraction of fixture models from standards.
H77|Tested|cascade|Renormalize to a common real single-ended port impedance.
H81|Tested|cutout|Export complex S, Y and Z matrices with named ports. Singular points are explicitly marked.
H82|Tested|channels|Transform a four-port channel and calculate differential, common and conversion terms.
H83|Tested|touchstone|Select a four-port from single-ended Touchstone 1 or 2 and export the reduced channel. Python writes full version 2 matrices with fixed real references.
H86|Limited|cutout|Export one electric near-field solution. Add calibrated radiation and far-field transforms.
H89|Tested|materials|Frequency-dependent surface impedance and wideband dielectric response.
H93|Limited|cutout|Infer feed widths from specified nets and layers. Add automatic return choice and pin groups.
H97|Limited|cutout|Meshed via walls and optional first-order barrel loss. Add mesh-qualified arrays and plating geometry.
H101|Limited|pair|Per-mode frequency data in JSON. Add general coupled matrix and interchange formats.
H104|Limited|cutout|Rectangular analysis window only. Add editable cutout geometry.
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
C7|Limited|dc|Load terminal voltages and a single-load loop resistance. Add independent multi-terminal resistance extraction.
C13|Limited|pdn|Evaluate a supplied lumped source and capacitor network. Add integrated pre-layout power planning.
C24|Tested|solid|Retain copper voids, drilled clearances and plated barrels.
C26|Limited|coverage|KiCad stackup to conductor volumes. No automatic transfer to a thermal board model.
C52|Tested|thermal|Solve steady three-dimensional heat conduction on tetrahedral copper volumes.
C53|Limited|thermal|Transient copper heating under a constant DC load. Add time-dependent power and assembled electronics.
C73|Limited|thermal|A global effective film and ambient anchors only. Add per-surface thermal boundary editing.
C30|Limited|board|Read selected KiCad geometry. Add other native layout interfaces and write-back.
C39|Limited|coverage|Isolate a mesh region. Add interactive model-object selection and placement previews.
C99|Limited|coverage|Detect shorts, missing data and volume mismatches. Add component collision and thermal setup diagnostics.
C107|Limited|materials|Compare roughness and mesh variants. Add parameter ranking and formal sensitivities.
C116|Limited|workbench|Generate HTML and CSV. Add user templates and comparisons across arbitrary runs.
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
A74|Limited|pair|Symmetric modal impedances. Add general multiconductor matrices.
A75|Tested|pair|Extract differential and common impedances from coupled potentials.
A76|Tested|channels|Measure propagation delay and frequency-dependent group delay.
A77|Tested|pair|Compute propagation constant and attenuation per unit length.
A78|Tested|pair|Compare loaded and vacuum capacitance to compute effective permittivity.
A79|Limited|channels|Specified matched near-end path. Add multi-aggressor network extraction.
A80|Tested|channels|Superpose a specified far-end aggressor from four-port data.
A82|Limited|stackup|One selected straight section. Add board-wide impedance and discontinuity scans.
A85|Limited|channels|Filtered linear channels only. Add W-elements and buffer models.
A86|Limited|tdr|Compute TDR from specified ports. Add automatic layout test setup.
A88|Limited|cascade|Insert four-port blocks. Add arbitrary N-port circuits.
A89|Tested|channels|Map polarity and reference of a differential port pair.
A94|Tested|cutout|Export port-level complex S, Y and Z versus frequency.
A95|Tested|compare|Compare complex mixed-mode matrix errors and plot selected channel traces at matching frequencies.
A99|Tested|channels|Generate periodic maximal-length NRZ sequences.
A100|Limited|channels|Per-aggressor cyclic shifts only. Add independent seeds and arbitrary patterns.
A102|Limited|audit|Specify data rate. Add separate command and clock ratios.
A103|Tested|audit|Associate named DQ conductors with one DQS pair and report skew.
A104|Limited|channels|Manually reverse the channel and change source and load. Add direction-specific device and burst behavior.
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
A164|Limited|thermal|Reuse KiCad copper solids for thermal analysis. Add substrate, components and enclosure geometry.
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
P26|Limited|cutout|Set feeds and DC sources explicitly. Add arbitrary excitations and pin group objects.
"""
