# Granta MI point import

The Python adapter accepts an already authenticated MI Scripting Toolkit session. It uses the [documented record lookup](https://dataflow-extensions.grantami.docs.pyansys.com/version/stable/examples/2_Scripting_Toolkit.html) and reads [point values and units](https://developer.synopsys.com/docs/granta-mi-scripting-toolkit-5-0/streamlined_api/attribute-values.md). No endpoint or credentials are taken from JSON.

```python
from emlab import granta, pair

def analyze(session, template, database_key, laminate_guid, foil_guid):
    substrate = dict(db_key=database_key, hguid=laminate_guid, dk="Relative permittivity", df="Loss tangent")
    foil = dict(db_key=database_key, hguid=foil_guid, conductivity="Electrical conductivity")
    settings = granta.pair_input(session, template, substrate, foil)
    return pair.solve(settings)
```

Use exact attribute names from your schema. The homogeneous template receives a constant dielectric and optional foil resistivity. For explicit ply stacks, use granta.dielectric(session, **substrate) as a material_library entry and reference it by name. Supported unit symbols are None or 1 for dimensionless values, % for percentage loss and S/m or MS/m for conductivity. Missing values, ranges and incompatible units fail. Check frequency, temperature and test method independently. Record the input values and approved record revision locally because a history GUID can resolve to a newer version.

The adapter reads selected properties without updating the database. Material values may appear in saved inputs and reports. Respect database sharing permissions. [Tests](../tests/test_granta.py) use synthetic in-memory clients and run a pair solve. No installed SDK or live database was exercised.
