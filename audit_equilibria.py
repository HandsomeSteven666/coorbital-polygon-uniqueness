"""Independent numerical search for zeros of equation (1) in the closure report."""

import argparse

import numpy as np
from scipy.optimize import root


def force_or_jacobian(free_angles, jacobian=False):
    angles = np.r_[0.0, free_angles]
    difference = angles[None, :] - angles[:, None]
    chord = 2 * np.abs(np.sin(difference / 2))
    np.fill_diagonal(chord, 1.0)
    if jacobian:
        weights = np.cos(difference) + 2 / chord**3 - 1 / (4 * chord)
        np.fill_diagonal(weights, 0.0)
        np.fill_diagonal(weights, -weights.sum(axis=1))
        return weights[1:, 1:]
    return (np.sin(difference) * (1 - chord**-3)).sum(axis=1)[1:]


def independent_check(free_angles):
    angles = np.sort(np.mod(np.r_[0.0, free_angles], 2 * np.pi))
    gaps = np.diff(angles, append=angles[0] + 2 * np.pi)
    if gaps.min() <= 1e-6:
        return np.inf, gaps
    x, y = np.cos(angles), np.sin(angles)
    chord = np.hypot(x[:, None] - x, y[:, None] - y)
    np.fill_diagonal(chord, 1.0)
    cross = x[:, None] * y - y[:, None] * x
    full_force = (cross * (1 - chord**-3)).sum(axis=1)
    return np.max(np.abs(full_force)), gaps


def deflated_system(free_angles, jacobian=False):
    # With angle zero fixed and no collisions, h vanishes only on regular polygons.
    n = len(free_angles) + 1
    phases = n * free_angles
    h = 4 * np.sum(np.sin(phases / 2)**2) / n
    force = force_or_jacobian(free_angles)
    multiplier = 1 + 1 / h
    if jacobian:
        gradient_h = 2 * np.sin(phases)
        return (multiplier * force_or_jacobian(free_angles, True)
                - np.outer(force, gradient_h) / h**2)
    return multiplier * force


def initial_angles(rng, n, mode):
    if mode in (0, 1):
        gaps = 2 * np.pi * rng.dirichlet(np.full(n, [8.0, 1.2][mode]))
    elif mode == 2:
        # A dense group on an arc, with one long complementary gap.
        span = rng.uniform(0.6 * np.pi, 1.7 * np.pi)
        gaps = np.r_[span * rng.dirichlet(np.full(n - 1, 5.0)), 2 * np.pi - span]
    else:
        # Two groups with independently varying gaps and unrestricted angles.
        gaps = rng.uniform(0.2, 1.2, n)
        gaps[[0, n // 2]] += rng.uniform(1, n / 2, 2)
        gaps *= 2 * np.pi / gaps.sum()
    return np.cumsum(gaps[:-1])


def run(n, trials, seed, deflate=False):
    rng = np.random.default_rng(np.random.SeedSequence([seed, n]))
    system = deflated_system if deflate else force_or_jacobian
    regular = unresolved = 0
    candidate_residuals = []
    for i in range(trials):
        try:
            with np.errstate(divide="raise", invalid="raise", over="raise"):
                fit = root(system, initial_angles(rng, n, i % 4),
                           jac=lambda v: system(v, True),
                           method="hybr", options={"xtol": 1e-11, "maxfev": 600})
                residual, gaps = independent_check(fit.x)
        except FloatingPointError:
            unresolved += 1
            continue
        if not np.isfinite(residual) or residual > 1e-8:
            unresolved += 1
        elif np.max(np.abs(gaps - 2 * np.pi / n)) < 1e-7:
            regular += 1
        else:
            candidate_residuals.append(residual)
            if len(candidate_residuals) == 1 or n >= 9:
                print(f"N={n} trial={i} residual={residual:.3g} gaps_rad={gaps.tolist()}")
    print(f"{n:3d} {trials:6d} {regular:7d} {len(candidate_residuals):12d} {unresolved:11d}",
          flush=True)
    return regular, len(candidate_residuals), unresolved


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sizes", type=int, nargs="+", default=[*range(8, 46), 64])
    parser.add_argument("--trials", type=int, default=64)
    parser.add_argument("--seed", type=int, default=20261208)
    parser.add_argument("--deflate", action="store_true",
                        help="Multiply the forces by a factor that diverges at the known regular solutions.")
    args = parser.parse_args()
    print("  N trials regular nonregular unresolved")
    totals = np.zeros(3, dtype=int)
    for size in args.sizes:
        counts = run(size, args.trials, args.seed, args.deflate)
        if size >= 9:
            totals += counts
    print(f"N>=9 totals: regular={totals[0]} nonregular={totals[1]} unresolved={totals[2]}")
