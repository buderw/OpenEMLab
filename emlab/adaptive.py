"""Adaptive sampling of complex S matrices on a fixed frequency grid."""
from collections import deque

import numpy as np


def sweep(f, evaluate, settings):
    """Return (S, diagnostics). evaluate(i) solves the full network at f[i]."""
    f = np.asarray(f, dtype=float)
    if (f.ndim != 1 or len(f) < 2 or not np.isfinite(f).all()
            or f[0] < 0 or np.any(np.diff(f) <= 0)):
        raise ValueError("Expected at least two increasing, finite, nonnegative frequencies.")
    if not isinstance(settings, dict) or settings.keys() - {"max_samples", "initial_samples", "tolerance"}:
        raise ValueError("adaptive_sweep accepts only max_samples, initial_samples and tolerance.")
    cap = settings.get("max_samples", len(f))
    initial = settings.get("initial_samples", 5)
    tolerance = settings.get("tolerance", .001)
    for name, count in (("max_samples", cap), ("initial_samples", initial)):
        if type(count) is not int or count < 2:
            raise ValueError(f"{name} must be an integer of at least two.")
    if type(tolerance) not in (int, float) or not np.isfinite(tolerance) or tolerance <= 0:
        raise ValueError("tolerance must be a positive finite number.")
    initial = min(initial, len(f))
    if initial > cap:
        raise ValueError("adaptive_sweep max_samples cannot cover the initial samples.")

    samples = {}

    def solve(i):
        if len(samples) >= cap:
            raise ValueError(f"Unresolved adaptive sweep at {f[i]:g} Hz. "
                             f"Increase max_samples beyond {cap} or run a direct sweep.")
        s = np.array(evaluate(i), dtype=complex, copy=True)
        if (s.ndim != 2 or s.shape[0] != s.shape[1] or not s.size
                or (samples and s.shape != samples[0].shape) or not np.isfinite(s).all()):
            raise ValueError(f"Expected a finite square S matrix of consistent size at index {i}.")
        samples[i] = s
        return s

    def predict(left, right, i):
        weight = (f[i] - f[left]) / (f[right] - f[left])
        return (1 - weight) * samples[left] + weight * samples[right]

    seeds = np.linspace(0, len(f) - 1, initial, dtype=int).tolist()
    for i in seeds:
        solve(i)
    pending = deque(zip(seeds, seeds[1:]))
    checks = []
    accepted = []
    while pending:
        left, right = pending.popleft()
        span = right - left
        if span <= 1:
            continue
        # Add an off-centre probe on wide intervals to reduce midpoint aliasing.
        probes = [(left + right) // 2]
        if span >= 8:
            probes.insert(0, left + span // 3)
        errors = []
        for i in probes:
            forecast = predict(left, right, i)
            error = float(np.max(np.abs(solve(i) - forecast)))
            if not np.isfinite(error):
                raise ValueError("Nonfinite adaptive sweep error.")
            errors.append(error)
        # A factor of two leaves margin between the checks and requested tolerance.
        refine = max(errors) > tolerance / 2
        checks.append(dict(interval=[left, right], indices=probes, errors=errors, refined=refine))
        if refine:
            pending.extend(zip([left, *probes], [*probes, right]))
        elif span > len(probes) + 1:
            accepted.extend(errors)

    # Reuse every direct solve, including validation points. Affine interpolation
    # with a shared real weight preserves symmetry and the contractive norm bound.
    indices = sorted(samples)
    result = np.empty((len(f), *samples[0].shape), dtype=complex)
    result[indices] = [samples[i] for i in indices]
    for left, right in zip(indices, indices[1:]):
        for i in range(left + 1, right):
            result[i] = predict(left, right, i)
    diagnostics = dict(
        method="piecewise linear complex S", tolerance=tolerance, max_samples=cap,
        initial_samples=initial, direct_samples=len(indices), interpolated_samples=len(f) - len(indices),
        direct_indices=indices, direct_frequency_hz=f[indices].tolist(), checks=checks,
        max_accepted_error=max(accepted, default=0.0),
        max_observed_error=max((max(c["errors"]) for c in checks), default=0.0),
    )
    return result, diagnostics
