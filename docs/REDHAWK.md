# Optional chip power comparison

With an existing licensed [PySeascape RedHawk-SC session](https://seascape.docs.pyansys.com/), the Python adapter can open a database, create a design view and request native voltage impact histograms. These operations can update vendor data and consume licensed resources. The application never opens a connection from JSON input.

```python
from emlab import redhawk

def compare_domain(gp, database, design_options, domain, read_voltage):
    db, view = redhawk.open_design(gp, database, design_options=design_options)
    return redhawk.compare(gp, view, domain, {"CPU": ["core"]}, read_voltage)
```

Use one domain from a rails or powerchain result. Map all loads to instance names. Supply a function taking the view and a native instance and returning the voltage in volts from your analysis. The function may need to access other solved views. Match reference potential, operating point, load and supply definitions before interpreting any difference. A design view alone does not calculate voltage drop.

Use `redhawk.voltage_impact(gp, **options)` with your installed version's histogram arguments. The toolkit does not standardize these options across versions. [Tests](../tests/test_redhawk.py) use an offline client and synthetic results. No live RedHawk-SC or Totem-SC execution was performed. Totem-SC is unsupported.
