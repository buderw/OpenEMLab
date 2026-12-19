# Sampled thermal power control

Run the [synthetic two-layer example](../examples/heatcontrol.json) from the project root.

```sh
python -m emlab heatcontrol examples/heatcontrol.json -o runs/heatcontrol
```

Python callers can use the same settings dictionary.

```python
import json
from pathlib import Path
from emlab import heatcontrol

settings = json.loads(Path("examples/heatcontrol.json").read_text())
for target in (55, 60, 65):
    r = heatcontrol.solve(dict(settings, target_C=target))
    print(target, r["peak_C"], r["steps_per_map"])
```

## Thermal grid

Specify cells as x and y counts with a common square pitch. Each layer adds one cell in the z direction. Layer zero faces the base cooling boundary. The model places a heat capacity at each cell center, with series half-cell thermal resistances to each neighbor and a base film resistance. Other faces are insulated. All cells start at ambient_C unless initial_C is supplied. Each time step uses backward Euler. The final_C array is ordered by z, then y, then x.

## Switching

Supply maps in strictly increasing total power order. Each entry deposits the specified watts in one zero-based [x,y,z] cell. Contributions add at repeated coordinates. An empty first map switches off all heat inputs.

At each step the controller takes the highest temperature among the sensor cells. The command equals integral plus kp_per_K times the target error minus kd_s_K times the measured temperature slope. The initial integral is bias, default 0.5. The controller clamps the command to the unit interval and rounds to the nearest evenly spaced map index. The maps can have unequal power increments.

Integral action accumulates ki_per_K_s times error times dt_s, bounded between zero and one. Integration pauses when it would drive the command farther beyond a saturated bound. A sensor reading at or above trip_C selects the first map and freezes integration until the reading reaches reset_C or below. A trip can still apply heat if the first map has nonzero power.

## Review

In transient.csv, the start temperature determines the map for the interval ending at end_s. Compare the end sensor value with the end hotspot to detect unobserved heating. energy_error_J compares supplied energy with base heat flow and change in stored energy.

Check controller rates and thermal resolution independently. Changing dt_s also changes the sampling rate. The model omits lateral heat losses from exposed faces, interface contact resistance, hardware delay and sensor noise. This is a software control experiment. It cannot establish safe shutdown behavior. [Tests](../tests/test_heatcontrol.py) cover a one-cell analytical thermal response, thermal hysteresis and energy conservation.
