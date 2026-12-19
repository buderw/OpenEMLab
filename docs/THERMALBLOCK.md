# Reusable thermal blocks

Run `python -m emlab thermalblock examples/thermalblock.json -o runs/thermalblock`. Define an unpowered [assembly](ASSEMBLY3D.md) and map public terminal labels to source volumes. The solver factors the three-dimensional heat equation and applies one watt uniformly to each volume in turn. The resulting matrix maps source powers to volume-average temperatures above ambient. It includes the original convection boundary.

Only **thermal_block.json** is intended for model exchange. It contains the public terminal names, film coefficient, format and thermal resistance matrix. The report, job folder and summary may contain the full private input. Review terminal names before sharing. Reduction omits internal geometry but can reveal effective thermal behavior. It provides no access control or encryption.

To reuse the model, replace assembly and ports with `"file":"runs/thermalblock/thermal_block.json"`. Keep cases, specify a power in watts at every terminal, and use a fresh output folder. The model assumes fixed contact conditions, geometry and film coefficient. Rebuild it after changes to the assembly or cooling. It cannot predict local peaks. [Regression tests](../tests/test_thermalblock.py) compare against volume-weighted means from the unreduced tetrahedra.
