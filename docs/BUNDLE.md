# Coupled uniform differential lanes

Use `emlab.bundle.solve(spec)` to extract one parallel section between two
reference planes. All conductors run straight along the same layer, with
equal widths, thicknesses and lengths. Lane numbering increases from
left to right, with positive copper on the left in **every** pair. The
viewing direction stays fixed at both ends.

```python
import numpy as np
from emlab import bundle

spec = dict(
    lanes=8, width_mm=0.16, gap_mm=0.18, pair_gap_mm=0.36,
    height_mm=0.1, thickness_mm=0.018, length_mm=45,
    er=3.65, tan_delta=0.008, cells_per_height=12,
    start_hz=125e6, stop_hz=40e9, points=320, z0_ohm=50,
)
r = bundle.solve(spec)
s = np.array(r["s_real"]) + 1j*np.array(r["s_imag"])
# Power-normalized differential rotation. Every unused wave port is matched.
dd = (s[:, ::2, ::2] - s[:, 1::2, ::2] - s[:, ::2, 1::2] + s[:, 1::2, 1::2])/2
sdd21 = dd[:, 8, 0]   # lane 1 through
sdd11 = dd[:, 0, 0]   # lane 1 reflection
next12 = dd[:, 1, 0]  # lane 1 to lane 2 near end
fext12 = dd[:, 9, 0]  # lane 1 to lane 2 far end
```

Both gap inputs specify clear edge-to-edge distances. Use `gap_mm` inside
a pair and `pair_gap_mm` between adjacent pairs. Both are required even
for a one-lane check. The lane pitch is twice the trace width plus both
gaps. Choose 1 to 16 lanes. The stack, conductivity, roughness, frequency
and termination inputs follow [PAIR.md](PAIR.md), including microstrip,
stripline, plies and face overrides. The mesh defaults to 8 cells per
substrate height and 10 heights of lateral padding. Pair synthesis and
field export are outside this API.

S has axes frequency, receiving port, incident port. The first 2N ports
are near 1+, near 1-, through near N-. The remaining 2N have the same
order at the far end. Use the returned `port_order` to check permutations
before comparing. At 50 ohms per conductor this rotation gives a 100 ohm
differential and 25 ohm common reference. For signed transmission use
20 log10 of the magnitude. Positive insertion loss and return loss use
the negative of the signed transmission and reflection dB respectively.

## Field extraction and propagation

The mesh covers the full transverse section including all trace rectangles,
dielectric regions and reference planes. Each strip receives a unit potential
in turn while the rest are grounded. Bilinear electrostatic FEM uses natural
zero normal flux at the outer sides and the open top. The returned Maxwell
capacitances are in F/m. External inductance in H/m is the inverse vacuum
capacitance divided by the square of light speed. At nominal permittivity
the positive definite characteristic impedance `characteristic_impedance_ohm` solves Zc C Zc = L.
Each `impedance_diff_ohm` value is the voltage difference into a semi-infinite
bundle driven with +1 and -1 ampere on the indicated pair and zero other
input currents. Coupling makes this distinct from an isolated pair result.

Each ply contributes its matrix of integrated field products, multiplied
by its relative complex permittivity spectrum at fixed nominal fields.
Conductor loss uses normalized vacuum charge patterns, including the
return current and off-diagonal terms. The trace surface matrix eigenvalues
use the same DC to skin effect interpolation as the single-pair model.
Plane loss has zero DC resistance. Roughness corrections are applied by
face. The frequency-domain multiconductor telegrapher equations use a
matrix exponential in a power-wave basis and repeated scattering
cascades of short sections. This preserves joint propagation, reflections,
common-mode conversion and crosstalk without fitting independent pairs.

## Example refinement check

For the illustrative geometry above, replacing the linear sweep with
`frequency_hz=[26.5625e9]` gives these signed results.

| Cells/height | Nodes | Lane 1 impedance (ohm) | Lane 1 through (dB) | Lane 1 to 2 far end (dB) |
|---:|---:|---:|---:|---:|
| 6 | 9,570 | 103.182 | -2.234 | -17.130 |
| 12 | 34,809 | 103.735 | -2.251 | -17.174 |
| 24 | 130,650 | 103.902 | -2.259 | -17.190 |

The 125 MHz sweep misses 26.5625 GHz. For direct comparison add that
sample explicitly or align both solvers' frequencies. Repeat refinement
and padding checks for the actual stack and all metrics of interest.
For resource control the implementation limits the full mesh to 250,000
nodes and four million node-excitation combinations, and the sweep to
five million complex S entries.

This check measures numerical sensitivity of a quasi-TEM model. It provides
no validation against hardware or Ansys. The solver meshes the transverse
section only. Model the OSFP connector, launch and vias separately using
compatible multiport data and reference planes. Plane cavities, discontinuities,
bend radiation, skew and higher-order modes require other models. Check
the returned warnings, especially at high frequencies or before deriving
group delay from a sparse sweep.
