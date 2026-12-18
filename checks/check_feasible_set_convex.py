"""Check if the feasible set F of the GRI-Mech 3.0 group has dents between its known points.

F is the set of points of the active parameters where all measurements of the group fit, |miss_i| <= u_i. The walk
figures draw the convex hull of the known points of F (the start point, the tested points of the walks that fit and
the corners). The hull shows the shadow of F only if F has no dents between these points: if F is convex, each point
on a straight line between two points of F is also a point of F.

This check simulates the midpoint of pairs of known points and counts the midpoints where the group fits:
- pairs of corners, because corners are far apart and a dent shows first between them;
- pairs of random known points.
It first simulates two corners again and compares their misses with the saved misses of step 9, to show that the
simulation settings are the same as in the run.

Result: results/minimal_new_walk/GRI-Mech_3.0_midpoint_check.npz and a printed summary.
Run: python -m checks.check_feasible_set_convex   (from k_ranges)
"""
import numpy as np

from minimal import fit_test, job, walk_to_corners
from minimal import problem as pr

MECHANISM = "GRI-Mech 3.0"
NEW_WALK = job.RESULTS / "minimal_new_walk"
CORNER_PAIRS = 30
RANDOM_PAIRS = 30
WORKERS = 4                      # a part of the laptop, because the Burke run uses the other cores
SEED = 20261216


def known_points(problem, start):
    """Return the start point, the tested points of all walks where the group fits, and the corners that fit."""
    points, corners = [start], []
    for k in range(len(problem.rows)):
        for side in ("low", "high"):
            walk = np.load(NEW_WALK / f"{problem.stem}_walks" / f"parameter_{k}_{side}.npz")
            calls = walk["call"]
            single = [c for c in np.unique(calls) if np.sum(calls == c) == 1]
            index = np.array([np.flatnonzero(calls == c)[0] for c in single], dtype=int)
            fits = np.nanmax(np.abs(walk["misses"][index]) / problem.u, axis=1) <= 1
            points.extend(walk["points"][index][fits])
            if np.nanmax(np.abs(walk["corner_miss"]) / problem.u) <= 1:
                corners.append(walk["corner"])
    return np.array(points), np.array(corners)


def main():
    problem, start = walk_to_corners.group_problem(MECHANISM, NEW_WALK)
    points, corners = known_points(problem, start)
    saved = np.load(NEW_WALK / f"{problem.stem}_verified_points.npz")
    generator = np.random.default_rng(SEED)
    corner_pairs = np.array([generator.choice(len(corners), 2, replace=False) for _ in range(CORNER_PAIRS)])
    random_pairs = np.array([generator.choice(len(points), 2, replace=False) for _ in range(RANDOM_PAIRS)])
    midpoints = np.vstack([0.5 * (corners[corner_pairs[:, 0]] + corners[corner_pairs[:, 1]]),
                           0.5 * (points[random_pairs[:, 0]] + points[random_pairs[:, 1]])])
    repeated = saved["point"][[1, 2]]
    with fit_test.simulation_pool(WORKERS) as pool:
        miss = pr.misses(pool, problem, np.vstack([repeated, midpoints]))
    difference = np.nanmax(np.abs(miss[:2] - saved["miss"][[1, 2]]) / problem.u)
    print(f"two corners simulated again: largest change of miss / u {difference:.2e}")
    worst = np.nanmax(np.abs(miss[2:]) / problem.u, axis=1)
    fits = worst <= 1
    for name, part in (("corner pairs", slice(0, CORNER_PAIRS)), ("random pairs", slice(CORNER_PAIRS, None))):
        print(f"{name}: {int(fits[part].sum())} of {len(worst[part])} midpoints fit; largest |miss| / u from "
              f"{worst[part].min():.3f} to {worst[part].max():.3f}")
    np.savez(NEW_WALK / f"{problem.stem}_midpoint_check.npz", midpoints=midpoints, miss=miss[2:],
             corner_pairs=corner_pairs, random_pairs=random_pairs, repeat_difference=difference)


if __name__ == "__main__":
    main()
