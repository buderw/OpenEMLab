"""Generate analytic acceptance data with the Python standard library."""
import cmath
import json
from math import exp, isclose, log, pi, sqrt
from pathlib import Path


def dc_loop():
    # Two identical isolated strips with ideal full-width end contacts.
    length, width, thickness = 0.1, 0.002, 35e-6
    rho, current, source = 1.724e-8, 5.0, 1.0
    r = rho * length / (width * thickness)
    assert isclose(2 * r, 0.04925714285714286)
    return {
        "case": "dc_loop",
        "input": dict(length_m=length, width_m=width, thickness_m=thickness,
                      rho_ohm_m=rho, load_A=current, supply_V=source,
                      strips=2, contact="full end faces, zero resistance"),
        "expected": dict(loop_ohm=2*r, drop_V=2*r*current, load_V=source-2*r*current,
                         return_rise_V=r*current, loss_W=2*r*current**2),
    }


def coax():
    # Ideal vacuum coax. Use the same constants in every solver.
    c, mu = 299792458.0, 4*pi*1e-7
    eps = 1/(mu*c*c)
    a, length, z = 0.001, 0.1, 50.0
    b = a*exp(2*pi*z/(mu*c))
    lp, cp = mu*log(b/a)/(2*pi), 2*pi*eps/log(b/a)
    assert isclose(sqrt(lp/cp), z) and isclose(1/sqrt(lp*cp), c)
    freq = [100_000_000*i for i in range(1, 31)]
    transmission = [cmath.exp(-2j*pi*f*length/c) for f in freq]
    return {
        "case": "vacuum_coax",
        "input": dict(inner_radius_m=a, shield_inner_radius_m=b, length_m=length,
                      mu_H_m=mu, epsilon_F_m=eps, conductor="PEC", port_ohm=z,
                      ports="TEM at both ends, inner positive, exp(+jwt)", frequency_Hz=freq),
        "expected": dict(L_H_per_m=lp, C_F_per_m=cp, Z0_ohm=z, delay_s=length/c,
                         S11_and_S22=[0, 0],
                         S21_and_S12_Re_Im=[[s.real, s.imag] for s in transmission]),
    }


if __name__ == "__main__":
    for case in (dc_loop(), coax()):
        path = Path(__file__).with_name(case["case"] + ".json")
        path.write_text(json.dumps(case, indent=2) + "\n", encoding="utf-8")
        print(path.name, list(case["expected"].items())[:4])
