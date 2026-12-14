# Eight differential pairs from KiCad

Use the synthetic [eight-lane board](../examples/eight.kicad_pcb) to check stackup extraction, port order and coupling before attaching a connector model. The example represents 45 mm of straight PCB routing with no connector, pad launches or vias.

Run this Python example from the repository root with the project dependencies installed.

```python
from emlab import bundle, routebank

params = routebank.extract({
    "board": "examples/eight.kicad_pcb",
    "nets": [[f"TX{i}_P", f"TX{i}_N"] for i in range(1, 9)],
    "reference_net": "GND",
    "cells_per_height": 6,
    "start_hz": 1e8,
    "stop_hz": 28e9,
    "points": 280,
    "z0_ohm": 50,
})
meta = params["route_metadata"]
print(meta["sha256"], meta["layer"], meta["reference_layers"])
print(meta["warnings"])
result = bundle.solve(params)
print(result["warnings"])
for port, xy in zip(result["port_order"], meta["ports_xy_mm"]):
    print(port, xy)
```

Check for 0.16 mm traces with a 0.18 mm edge gap within each pair and 0.36 mm between neighboring pairs. The copper is 0.018 mm thick over 0.1 mm of dielectric with relative permittivity 3.65 and loss tangent 0.008. The solver defaults to smooth conductors. Set `trace_roughness` and `plane_roughness` explicitly when matching a fabricated stackup.

## Mapping to a reference simulation

* Each list entry supplies the positive net first and the negative net second. The complete list must follow the physical transverse order. Check the polarity against the schematic. The extractor trusts the supplied names.
* The near end has the smaller X coordinate, or smaller Y for vertical runs. Segment drawing direction has no effect. In this example ports 1 through 16 are at X = 5 mm and ports 17 through 32 are at X = 50 mm. Each end starts with lane 1 P and N and finishes with lane 8 P and N.
* Compare at the same trace centerline endpoints with the same reference conductor, port order, impedance, material assumptions and frequency grid. Keep every unused single-ended port matched. Inspect both sets of warnings and refine the transverse mesh before comparing losses.
* For a PCB plus OSFP comparison, connect the far ports to a separately characterized connector model. Verify its pin mapping and reference planes so the launch appears exactly once.

## Geometry limits

The extractor takes 2 to 16 pairs. Every selected signal net must consist of one uninterrupted straight run of equal length, width and layer across all conductors. Collinear segments can join end to end. Use a separate board cutout for the parallel section of a larger route. Preserve the stackup and refill and save the return zones before extraction.

The extractor checks saved reference copper across the bank plus three dielectric heights on each side, on both adjacent copper layers for stripline. It rejects skew, irregular spacing, signal vias, bends and holes in that required return area. The coupled solver meshes a uniform transverse cross section. Pad launches, plane edges, coplanar ground, unselected traces and three-dimensional discontinuities remain outside this model.
