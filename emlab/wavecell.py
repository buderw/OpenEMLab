"""2D scalar E_y scattering from an x-periodic dielectric grating."""
from pathlib import Path
import csv
import numpy as np
from scipy import sparse
from . import linear
from . import report


def _integer(n, low, high):
    if type(n) is not int or not low <= n <= high:
        raise ValueError(f"Use an integer in [{low}, {high}].")
    return n


def _number(v, low, high):
    if type(v) not in (int, float) or not low <= v <= high:
        raise ValueError(f"Use a finite value in [{low}, {high}].")
    return float(v)


def _cell(spec):
    nx = _integer(spec["columns"], 4, 128)
    air = _integer(spec["air_rows"], 2, 200)
    pml = _integer(spec["pml_rows"], 6, 200)
    layers = spec["layers"]
    if not 1 <= len(layers) <= 100:
        raise ValueError("Use 1 to 100 layers.")
    total = sum(_integer(a["rows"], 1, 500) for a in layers)
    nz = total + 2*(pml+air)
    if nx*nz > 24000:
        raise ValueError("Cell exceeds 24000 nodes.")
    eps = np.ones((nz,nx), complex)
    start = pml+air
    for layer in layers:
        left = _integer(layer.get("first",0), 0, nx-1)
        right = _integer(layer.get("stop",nx), left+1, nx)
        er = _number(layer["er"], 1, 100)
        loss = _number(layer.get("tan_delta",0), 0, 1)
        eps[start:start+layer["rows"],left:right] = er*(1+1j*loss)
        start += layer["rows"]
    return eps, air, pml


def _point(eps, air, pml, k, angle, backend="cpu"):
    # Dimensionless wave numbers in radians per grid step, exp(-jwt).
    nz, nx = eps.shape
    q = k*np.sin(angle)
    orders = q + 2*np.pi*np.fft.fftfreq(nx)
    transverse = 4*np.sin(orders/2)**2
    beta = 2*np.arcsin(np.sqrt(np.maximum(k*k-transverse,0))/2)
    b = beta[0]
    x = np.arange(nx)
    z = np.arange(nz) - pml-air + .5
    incident = np.exp(1j*(b*z[:,None]+q*x))
    phase = np.exp(1j*q*nx)
    dx = sparse.diags([np.ones(nx-1), -2*np.ones(nx), np.ones(nx-1)],
                      [-1,0,1], dtype=complex, format="lil")
    dx[0,-1], dx[-1,0] = phase.conjugate(), phase

    # Stretched second derivative s^-1 d_z (s^-1 d_z). Exterior ghost values vanish.
    def inverse_stretch(j):
        depth = np.maximum(0, np.abs(j-nz/2)-(nz/2-pml))
        return 1/(1+1j*21/(b*pml)*(depth/pml)**2)
    faces = inverse_stretch(np.arange(nz+1))
    centers = inverse_stretch(np.arange(nz)+.5)
    dz = sparse.diags([faces[1:-1], -faces[:-1]-faces[1:], faces[1:-1]], [-1,0,1])
    a = sparse.kronsum(dx.tocsr(), sparse.diags(centers)@dz, format="csc")
    a += sparse.diags(k*k*eps.ravel(),format="csc")
    rhs = -k*k*(eps-1)*incident
    scattered = linear.solve(a,rhs.ravel(),backend).reshape(eps.shape)
    field = scattered + incident
    if not np.isfinite(field).all():
        raise ValueError("Nonfinite field. Check resonances and mesh.")
    # Flux of each propagating order on a centered finite-difference grid.
    lo, hi = pml+air-1, nz-pml-air
    def modes(row):
        return np.fft.fft(row*np.exp(-1j*q*x))/nx
    reflected = modes(scattered[lo])
    transmitted = modes(field[hi])
    r = reflected[0]*np.exp(1j*b*z[lo])
    t = transmitted[0]*np.exp(-1j*b*z[hi])
    weights = np.sin(beta)/np.sin(b)
    R = weights@abs(reflected)**2
    T = weights@abs(transmitted)**2
    loss = k*k*np.sum(eps.imag*abs(field)**2)/(nx*np.sin(b))
    return dict(r_real=float(r.real),r_imag=float(r.imag),t_real=float(t.real),t_imag=float(t.imag),
                R=float(R),T=float(T),absorption=float(loss),balance_error=float(1-R-T-loss),
                propagating_orders=int(np.count_nonzero(beta)))


def solve(spec,out=None):
    eps, air, pml = _cell(spec)
    h = _number(spec["step_mm"], 1e-6, 1e4)*1e-3
    angle = np.deg2rad(_number(spec["angle_deg"], -75, 75))
    freqs = spec["frequency_hz"]
    if not 2 <= len(freqs) <= 101:
        raise ValueError("Supply two to 101 frequencies.")
    f = np.array([_number(v,1,1e15) for v in freqs])
    k = 2*np.pi*f*h/299792458
    if np.any(np.diff(f)<=0) or k[-1]*np.sqrt(eps.real.max()) > np.pi/4:
        raise ValueError("Require increasing frequencies and at least eight cells per material wavelength.")
    rows = [_point(eps,air,pml,v,angle,spec.get("backend","cpu")) for v in k]
    peak = max(row["R"] for row in rows)
    error = max(abs(row["balance_error"]) for row in rows)
    warnings = ["Scalar 2D periodic TE cell in air. Check stability under mesh, air gap and PML refinement."]
    if error > .005:
        warnings.append("Power imbalance above 0.5%. Refine the mesh and enlarge the absorbing regions.")
    if any(row["propagating_orders"]>1 for row in rows):
        warnings.append("Multiple diffraction orders. Verify near-grazing waves with thicker PML.")
    result = dict(headline=f"{100*peak:.3g}% peak reflected power", peak_reflectance=peak,
                  max_balance_error=error, sweep=rows, warnings=warnings, assumptions=spec)
    if out is not None:
        out=Path(out)
        out.mkdir(exist_ok=True, parents=True)
        with (out/"sweep.csv").open("w",encoding="utf8",newline="") as stream:
            writer=csv.writer(stream)
            writer.writerow(["Hz",*rows[0]])
            for hz,row in zip(f,rows):
                writer.writerow([hz,*row.values()])
        charts=[dict(name=title,x=f,xunit="Hz",yunit="fraction",
                     lines={key:[row[key] for row in rows] for key in keys})
                for title,keys in [("Power fractions",["R","T","absorption"]),
                                   ("Power closure",["balance_error"])]]
        report.render(out/"report.html","Periodic dielectric cell",result,charts)
    return result
