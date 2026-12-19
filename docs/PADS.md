# PADS ASCII route coupons

Run `python -m emlab pads examples/pads.json -o runs/pads` to import [synthetic straight routes](../examples/pads.asc). The [PADS Layout ASCII Format Specification](https://www.freecalypso.org/pub/CAD/PADS/pdfdocs/Ppcb_ASCII.pdf#page=51) describes the connection-oriented records. Header units are described on pages 10 through 12.

Export only ROUTE with a POWERPCB 30-layer-mode header and END marker. Supported header scales are METRIC, MILS and BASIC. Supply a separate rectangular outline, stack and layer map. Use origin_mm for the lower-left source location in millimeters. The importer changes from upward-positive source Y to downward-positive board Y. Each segment uses the starting coordinate's layer and width. Use explicit positive widths and zero flags. End each connection on layer marker 65 or legacy marker 31.

Inspect imported.kicad_pcb and compare reported lengths and gaps. The importer rejects unsupported sections, arcs, layer changes and partial routes. Pin names are metadata. Pads, pours, library geometry, rules, placement and signal attributes are excluded. Use this narrow path for route coupons without vias and import richer board data separately.
