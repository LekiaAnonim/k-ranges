"""The check of the minimal steps 8, 9 and 10 on the hand-worked example, where the true answer is known.

The example has two parameters (ln k0(Ar) of H + O2 + M and ln k of H + O2 <=> O + OH) and three measurements (A, B
and C). The check of step 9 (checks/check_verified_ranges.py) simulated a grid of 21 x 21 points over the allowed box
directly, and it keeps the miss of each measurement at each grid point. From this grid, the check knows:
  - the largest group: the most measurements that fit together at one grid point;
  - the range of each parameter over the grid points where the group fits.
The check compares the result of each minimal step with the grid:
  1. Step 8, first part: the group of largest_group.py has as many measurements as the largest group of the grid.
  2. Step 9: the verified range contains the range of the grid points where the group fits. When it does not, the
     walk stops short, and the shortfall says by how much.
  3. Step 10: the proven range contains the range of the grid points where the group fits, and every face passes.
  4. Step 10: no point BEYOND past a proven end fits the group. On the line BEYOND past each proven end that is inside
     the allowed box, the other parameter takes SCAN_POINTS values over its allowed range, and direct simulation
     tests each point. The grid alone cannot show a false proven end between two grid points (grid steps 0.080 and
     0.072).
The subcommand grid-start writes the group file of the grid (the largest group, and the grid point where it fits with
the smallest largest |miss| / u). Then the walk and steps 9 and 10 run on the true group, apart from a failure of the
search for the group.
usage (from k_ranges): python -m checks.check_minimal_on_grid compare --out DIR
                       python -m checks.check_minimal_on_grid grid-start --out DIR
"""
import argparse
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

from minimal import core
from minimal import fit_test
from minimal import problem as pr

GRID = core.RESULTS / "verified_ranges_check"
PARAMETER_ROWS = [25, 35]
MEASUREMENT_ROWS = [262, 542, 214]
LABELS = "ABC"
BEYOND = 0.01
SCAN_POINTS = 201
SOLVER_TOLERANCE = 1e-6          # a bound at an allowed limit differs from it by about 1e-10 (solver tolerance)


def letters(group):
    """Return the labels of the measurements of a group, for example "AB"."""
    return "".join(label for label, member in zip(LABELS, group) if member)


def grid_of(name):
    """Return the grid axes and the misses in uncertainties (a, b, measurement) of the check of step 9."""
    saved = np.load(GRID / f"grid_{core.core_file(name).stem}.npz")
    return saved["a"], saved["b"], saved["miss"]


def largest_grid_group(miss):
    """Return the largest set of measurements that fit at one grid point (the set that fits at the most grid points
    when two sets have the same size) and the grid point where it fits with the smallest largest |miss| / u."""
    fits = np.abs(miss) <= 1
    count = fits.sum(axis=2)
    sets = {tuple(fits[i, j]) for i, j in zip(*np.nonzero(count == count.max()))}
    group = np.array(max(sets, key=lambda s: int(np.all(fits == np.array(s), axis=2).sum())))
    margin = np.where(np.all(fits[:, :, group], axis=2), np.max(np.abs(miss[:, :, group]), axis=2), np.inf)
    return group, np.unravel_index(np.argmin(margin), margin.shape)


def grid_start(out):
    """Write the group file of the grid for each mechanism."""
    out.mkdir(parents=True, exist_ok=True)
    for name in core.MECHANISMS:
        a, b, miss = grid_of(name)
        group, (i, j) = largest_grid_group(miss)
        np.savez(out / f"{core.core_file(name).stem}_group.npz", parameter_rows=np.array(PARAMETER_ROWS),
                 measurement_rows=np.array(MEASUREMENT_ROWS), start=np.array([a[i], b[j]]), group=group,
                 miss=miss[i, j] * pr.problem_of(name, PARAMETER_ROWS, MEASUREMENT_ROWS).u, history=np.array([]))
        print(f"{name}: grid group {letters(group)}; start ({a[i]:.4f}, {b[j]:.4f})")


def fit_beyond(pool, problem, k, end, side):
    """Return the number of points on the line BEYOND past a proven end (side -1: low end, 1: high end) where the
    group fits in direct simulation, or nan when the line is outside the allowed box (check 4)."""
    value = end + side * BEYOND
    if not problem.low[k] <= value <= problem.high[k]:
        return np.nan
    points = np.empty((SCAN_POINTS, 2))
    points[:, k], points[:, 1 - k] = value, np.linspace(problem.low[1 - k], problem.high[1 - k], SCAN_POINTS)
    return int(pr.fits(pr.misses(pool, problem, points), problem).all(axis=1).sum())


def compare(out):
    """Print and write the comparison of each step with the grid."""
    with ProcessPoolExecutor(max_workers=fit_test.WORKERS) as pool:
        rows = [row for name in core.MECHANISMS for row in compared(pool, name, out)]
    table = pd.DataFrame(rows)
    table.to_csv(out / "check_on_grid.csv", index=False, float_format=core.FULL_PRECISION)
    print(table.round(4).to_string(index=False))


def compared(pool, name, out):
    """Return the rows of the comparison of one mechanism (checks 1 to 4)."""
    stem = core.core_file(name).stem
    a, b, miss = grid_of(name)
    best, _ = largest_grid_group(miss)
    group = np.load(out / f"{stem}_group.npz")["group"]
    problem = pr.problem_of(name, PARAMETER_ROWS, np.array(MEASUREMENT_ROWS)[group])
    members = np.all(np.abs(miss[:, :, group]) <= 1, axis=2)
    axes = (a, b)
    proven = pd.read_csv(out / f"{stem}_proven.csv")
    rows = []
    for k, row in enumerate(PARAMETER_ROWS):
        values = np.where(members, axes[k][:, None] if k == 0 else axes[k][None, :], np.nan)
        grid_low, grid_high = np.nanmin(values), np.nanmax(values)
        entry = proven.iloc[k]
        rows.append({"mechanism": name, "parameter_row": row, "group": letters(group),
                     "largest_grid_group": letters(best),
                     "grid_points_that_fit": int(members.sum()), "grid_low": grid_low, "grid_high": grid_high,
                     "verified_low": entry.verified_low, "verified_high": entry.verified_high,
                     "shortfall": max(0.0, entry.verified_low - grid_low, grid_high - entry.verified_high),
                     "proven_low": entry.proven_low, "proven_high": entry.proven_high,
                     "proven_contains_grid": bool(entry.proven_low <= grid_low + SOLVER_TOLERANCE
                                                     and grid_high <= entry.proven_high + SOLVER_TOLERANCE),
                     "failed_faces": entry.failed_faces if isinstance(entry.failed_faces, str) else "",
                     "fit_beyond_proven_low": fit_beyond(pool, problem, k, entry.proven_low, -1),
                     "fit_beyond_proven_high": fit_beyond(pool, problem, k, entry.proven_high, 1)})
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("command", choices=["compare", "grid-start"])
    parser.add_argument("--out", type=lambda path: core.HERE / path, required=True)
    arguments = parser.parse_args()
    (compare if arguments.command == "compare" else grid_start)(arguments.out)
