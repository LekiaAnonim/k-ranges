"""Simulate the misses of all group measurements along straight lines through the allowed box of GRI-Mech 3.0.

Each line starts at a fitting point that gives a verified end. The line keeps all other parameters at the values of
this point and moves one parameter from its allowed low limit to its allowed high limit. The direct simulation at
each point of the line gives the true miss of each of the 429 group measurements.

The figure script figures/surrogate_misses.py compares these true misses with the quadratic surrogates of the
allowed box. The comparison shows where the surrogate test |q_i| <= u_i + epsilon_i can exclude a point and where
the true misses exclude it.

The output is results/minimal/surrogate_miss/GRI-Mech_3.0_lines.npz.

Run: python -m checks.surrogate_miss_lines
"""
import numpy as np
import pandas as pd

from checks import gate_global_search as global_search
from minimal import core
from minimal import fit_test
from minimal import job
from minimal import walk_to_corners

MECHANISM = "GRI-Mech 3.0"
# Each line is (parameter row, side of the verified end). These ends have the largest gaps between the verified end
# and the allowed limit.
LINES = ((0, "low"), (1, "high"), (67, "low"))
POINTS_ON_LINE = 41
FOLDER = "surrogate_miss"


def line_points(base, k, low, high, count):
    """Return count points that are equal to base except in parameter k, which goes from low to high."""
    values = np.linspace(low, high, count)
    points = np.repeat(base[None, :], count, axis=0)
    points[:, k] = values
    return points


def main():
    out = job.OUT
    problem, _ = walk_to_corners.group_problem(MECHANISM, out)
    stem = core.core_file(MECHANISM).stem
    verified = pd.read_csv(out / f"{stem}_verified.csv")
    fitting = np.load(out / f"{stem}_verified_points.npz")
    rows = list(problem.rows)
    m = len(problem.u)
    saved = {"rows": [], "sides": [], "base": [], "points": [], "misses": [], "base_misses": []}
    with fit_test.simulation_pool() as pool:
        for row, side in LINES:
            k = rows.index(row)
            entry = verified[verified["parameter_row"] == row].iloc[0]
            base = fitting["point"][int(entry[f"{side}_point"])]
            points = line_points(base, k, problem.low[k], problem.high[k], POINTS_ON_LINE)
            misses = global_search.simulated(pool, problem, points, np.arange(m))
            saved["rows"].append(row)
            saved["sides"].append(side)
            saved["base"].append(base)
            saved["points"].append(points)
            saved["misses"].append(misses)
            saved["base_misses"].append(fitting["miss"][int(entry[f"{side}_point"])])
            largest = np.nanmax(np.abs(misses) / problem.u, axis=1)
            print(f"row {row} {side}: {np.sum(largest <= 1)} of {len(points)} points fit; largest |miss| / u from "
                  f"{np.nanmin(largest):.2f} to {np.nanmax(largest):.2f}", flush=True)
    folder = out / FOLDER
    folder.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(folder / f"{stem}_lines.npz", **{key: np.array(value) for key, value in saved.items()})


if __name__ == "__main__":
    main()
