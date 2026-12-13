# Three-dimensional field verification

The first full-wave implementation uses scikit-fem and sparse direct factorization. Both experiments discretize the frequency-domain curl-curl Maxwell equation with lowest-order Nédélec edge elements on tetrahedra. The phasor convention is exp(+jωt). The slab loss model uses relative permittivity εr(1−j tanδ). The solver retains complex phase. Only the port networks are exported.

## TEM fixture

The [verification example](../examples/wave.json) has PEC plates, magnetic side walls and two matched TEM planes. Its exact voltage transmission is exp(−jβL) and the reflection vanishes. The reference impedance is the dielectric wave impedance times height divided by width. The solver projects the fields onto unit-amplitude port profiles in both directions.

The three grids 1×1×9, 2×2×18 and 4×4×36 reduce the maximum complex transmission error from 3.17e−4 to 1.59e−4 to 4.67e−5. On the finest grid, peak reflection magnitude is 1.84e−4 and peak phase error is 0.00268 degrees over the six test frequencies. [Inspect results](../runs/wave/report.html).

## Four-port microstrip coupon

The [four-port study](../examples/pair3d.json) uses two zero-thickness PEC traces on a dielectric slab over a PEC plane. The sides and top are magnetic walls. At each end, four total voltage functionals integrate vertical fields between ground and the corresponding strip, averaged across its width. The transpose applies the reciprocal sheet-current feed. A reference-resistance term loads every port while each input is excited in turn. The plane of each feed is the measurement plane.

The result includes the end launches. The current geometry supports a single straight cross-section. Radiation, absorbing boundaries, connectors, vias and finite copper losses remain outside this experiment. The CLI limits this local worker to 6,000 structured cells before tetrahedralization and 201 nonzero frequencies. Run at least two frequencies for the network report. Monitor memory when refining.

### Sensitivity at 3.2 GHz

Reproduce [the comparison data](../benchmarks/comparison.json) with `python -m benchmarks.compare` from the project root. It uses a 5 mm coupon and three neighboring frequencies for the phase derivative.

| Case | IL dB | Near RL dB | Differential delay ps |
|---|---:|---:|---:|
| 2D quasi-TEM, no launches | 0.0350 | 27.39 | 27.92 |
| 3D coarse | 0.1556 | 15.73 | 29.19 |
| 3D base | 0.0362 | 29.55 | 28.85 |
| 3D twice the air padding | 0.0365 | 29.21 | 28.82 |
| 3D twice the longitudinal resolution | 0.0347 | 31.25 | 29.21 |

The padding study preserves the mesh close to the conductors. The remaining longitudinal sensitivity is about 1.7 dB in return loss. Treat absolute 3D return loss and very small mode conversion as provisional. The symmetry of the physical coupon makes mesh asymmetry especially visible in conversion. Reciprocity and conservation are necessary checks. They cannot establish port accuracy or convergence.

Further qualification needs independent transverse refinement, port calibration, absorbing boundaries where appropriate, another full-wave implementation and measured data. The vacuum coax benchmark is still analytic reference data only.
