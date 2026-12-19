# IBIS package matrix export

Run `python -m emlab ibispkg examples/ibispkg.json -o runs/ibispkg`. The [example](../examples/ibispkg.json) combines a geometry path and two explicit supply paths. The output is a standalone package.pkg for a matching component [Package Model] reference.

Each pin has a unique identifier of one to five alphanumeric or underscore characters, a net label for the report, and a path in series order. The pin list determines matrix order. The tool does not create the component pin table. Each element is either positive R_ohm, L_H and C_F or a [package geometry](PACKAGE3D.md) entry. Dimensions are in mm. The local wire-over-plane approximation omits frequency dependence and mutual fields. Verify geometry continuity independently. The tool sums each element's R, L and ground C into one lumped path. Optional positive mutual_F values between pin pairs add capacitance to both diagonal entries and subtract it from both off-diagonal entries.

The ASCII output follows the single-section full-matrix organization in [IBIS 7.2 section 7](https://ibis.org/ver7.2/ver7_2.pdf#page=190). The [tests](../tests/test_ibispkg.py) verify upper-triangle lengths, row ordering and capacitance conservation. No independent parser validation or importer interoperability test has been performed.
