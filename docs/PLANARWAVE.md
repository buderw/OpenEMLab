# Parallel-plate wave network

Run `python -m emlab planarwave examples/planarwave.json -o runs/planarwave` for the [necked KiCad plane pair](../examples/planarwave.kicad_pcb).

The model uses the overlapping copper of two adjacent planes in the existing plane importer. Select a power net and layer and a return net and layer. Supply a positive mesh_mm and increasing frequency_hz samples. Each extreme along axis x or y must have a single continuous straight aperture. Terminal 1 is the minimum coordinate. The example includes finite-thickness skin effect. Use the planes solver settings for skin_effect and sheet roughness.

The 2.5D approximation retains propagation, lateral scattering and standing waves of a single vertical electric field mode. It solves a scalar Helmholtz equation over the plane overlap with linear triangular FEM and consistent area mass. The series sheet impedance adds both conductor sheets and the magnetic gap term. Shunt displacement through the dielectric stack includes loss. Magnetic walls terminate unexcited edges. Uniform aperture voltage at each port reduces the system to two electrical terminals, each loaded by reference_ohm. The solver excites both ports separately to export channel.s2p with the positive j omega t convention.

The optional drives array superposes coherent excitations by port, amplitude and phase_deg at every frequency. Choose voltage_V for a matched Thevenin open voltage, current_A for matched Norton short current, or plane_wave_V_m for a guided incident electric field across the gap at the chosen reference impedance. Match the reference to the aperture characteristic impedance for a physical traveling wave. Voltages and currents are RMS. Read complex terminal voltages and total accepted power in sweep.csv.

This model excludes free-space illumination, edge radiation, vertical transitions and higher vertical modes. Check aperture width against transverse cutoffs and vary mesh pitch and port locations to test convergence. The [tests](../tests/test_planarwave.py) compare phase and matching with a uniform line, check cancellation between drives and verify passivity and reciprocity.
