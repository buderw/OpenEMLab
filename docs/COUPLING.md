# Coupled electrical and thermal studies

## RF metal faces and absorbed power

```powershell
python -m emlab rfheat examples/rfheat.json -o runs/rfheat
```

The `coupon` is a uniform [three-dimensional four-port](WAVE.md) with finite conductor thickness. Each `incident_W` entry is the average power of a distinct frequency tone entering the near differential port. The other incident waves are zero. The solver integrates tangential electric field energy with the real part of surface admittance for metal loss. Each dielectric region contributes its volume electric field integral weighted by −ωε₀ Im(εr). Both use the same incident wave normalization. At every frequency, heat as a fraction of incident power must agree with one minus the total outgoing power fraction to within 1e-6. A failure stops the thermal run.

Assign `face_roughness` overrides on a [uniform pair](MATERIALS.md) or 3D coupon. Supported keys are trace_top, trace_bottom, trace_sides, plane_lower and, for a stripline, plane_upper. Each override accepts a smooth, Hammerstad or Huray object. Absent entries inherit the general trace or plane value. The quasi-static model shares corner reaction according to adjacent contour lengths. The 3D coupon uses independent surface integrals. For routed [KiCad cutouts](CUTOUT.md), the sheet faces use trace_top, trace_bottom, plane_top and plane_bottom, with top toward F.Cu. Barrel roughness remains a separate setting.

The three-tone example supplies 4 W total. It predicts about 39.76 mW deposited in copper and 49.07 mW in dielectric. The two [thermal nodes](HEATNET.md) represent copper and laminate. The solver updates copper resistivity using the specified temperature coefficient, default 0.00393/K at 20 °C. It stops when the copper node changes less than 0.001 K or raises an error after 20 iterations. The example reaches 34.34 °C copper in three iterations. The report and `thermal.csv` record the iteration history. The final `channel.s4p` uses the last electrical solve.

The model groups all conductors into one temperature and all dielectrics into another. Roughness dimensions and dielectric properties stay fixed. This test cannot resolve via hot spots, nonlinear harmonics or device self-heating. Its coarse mesh and cooling values are illustrative.

## Transient package and rail coupling

```powershell
python -m emlab mission examples/mission.json -o runs/mission
```

A [power rail](RAILS.md) drives loads in an [extracted package](PACKAGE.md). The `layers` dictionary maps each uniquely named dissipative branch and load to exactly one stack layer. The `profile.file` CSV begins with duration_s, followed by all load names in the order declared in the rail. Values are amperes held over each interval. The study divides each interval into equal steps no longer than dt_s. Use fixed sense placement. Current limits report violations without clipping currents.

The solver recomputes electrical power using layer-average temperatures for tabulated resistances. Dissipation is distributed over each assigned layer in proportion to cell area. The backward Euler thermal solve repeats from the same previous time point until the maximum temperature update is below 1e-5 K. Failure to converge within 30 iterations aborts the study. Every accepted step checks source power against delivered heat, storage and ambient cooling.

The 22 s demonstration delivers 11 J. With a 0.25 s step it predicts a 60.65 °C peak and 1.03967 V minimum against a 1.04 V requirement. [Tests](../tests/test_mission.py) repeat the calculation at half the step size. The voltage shortfall is too small to draw a hardware conclusion from these assumptions.

The model treats every watt delivered to loads as local heat. It omits converter losses, current redistribution inside individual branches and material variations outside the supplied resistance tables. The transient CSV reports the endpoint of each step. Layer and load order in the summary map the numbered CSV columns back to names.
