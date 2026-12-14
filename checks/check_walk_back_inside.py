"""A test of the first program and the edge margin of the walk (minimal/walk_to_corners.py). Together they move the
measurements on the edge back inside their band.

In the cluster run of 2026-12-10, each of the 34 walks of GRI-Mech 3.0 had a rejected step in every round, and the 34
walks went only 0.023 to 0.074 of the allowed width. Later, the gate tests found fitting points (points where the whole
group fits in direct simulation) much further out. This test walks again from the same start point to some corners
where the gap is largest, with the first program and with at most MOST_ROUNDS rounds. For each corner, it compares
the corner of the new walk with the corner of the cluster run and with the furthest known fitting point. It then
simulates the group again at each new corner, to show that the group fits there.

The walks print one line for each round. The test writes <out>/check_walk_back_inside.csv.
run (from k_ranges): python -m checks.check_walk_back_inside
"""
import time

import numpy as np
import pandas as pd

from minimal import core
from minimal import fit_test
from minimal import problem as pr
from minimal import walk_to_corners

MECHANISM = "GRI-Mech 3.0"
OUT = core.RESULTS / "minimal"
FITTING_POINTS = OUT / "gate_global_search" / "GRI-Mech_3.0" / "fitting.npz"
# (index of the active parameter, sign): rows 6 and 12 of the parameters table, the high corners
CORNERS = ((2, -1), (3, -1))
MOST_ROUNDS = 12


def main():
    walk_to_corners.MOST_ROUNDS = MOST_ROUNDS
    problem, start = walk_to_corners.group_problem(MECHANISM, OUT)
    old = np.load(OUT / f"{problem.stem}_corners.npz", allow_pickle=True)
    known = np.load(FITTING_POINTS)["point"]
    rows = []
    with fit_test.simulation_pool() as pool:
        start_miss = pr.misses(pool, problem, start)[0]
        if not pr.fits(start_miss, problem).all():
            raise RuntimeError("the group does not fit at the start point")
        began = time.perf_counter()
        start_slopes = pr.central_slopes(pool, problem, start)
        print(f"slopes at the start point: {2 * start_slopes.size} simulations in "
              f"{time.perf_counter() - began:.0f} s", flush=True)
        for k, sign in CORNERS:
            side = "low" if sign == 1 else "high"
            print(f"parameter {k} (row {problem.rows[k]}), {side} corner", flush=True)
            began = time.perf_counter()
            p, miss, rounds, simulations, reason = walk_to_corners.walk(
                pool, problem, start, start_miss, start_slopes, k, sign, report=lambda text: print("  " + text,
                                                                                                    flush=True))
            seconds = time.perf_counter() - began
            again = pr.misses(pool, problem, p)[0]
            index = np.flatnonzero((old["parameter"] == k) & (old["side"] == sign))[0]
            furthest = known[:, k].min() if sign == 1 else known[:, k].max()
            rows.append({"parameter_row": problem.rows[k], "side": side, "start": start[k],
                         "cluster_corner": old["corner"][index][k], "new_corner": p[k],
                         "furthest_known_fitting_point": furthest,
                         "allowed_end": problem.low[k] if sign == 1 else problem.high[k],
                         "new_over_allowed_width": abs(p[k] - start[k]) / problem.width[k],
                         "cluster_over_allowed_width": abs(old["corner"][index][k] - start[k]) / problem.width[k],
                         "rounds": rounds, "simulations": simulations, "seconds": seconds, "reason": reason,
                         "group_fits_again": bool(pr.fits(again, problem).all()),
                         "largest_miss_over_u": float(np.max(np.abs(again) / problem.u))})
            print(pd.Series(rows[-1]).to_string(), flush=True)
    table = pd.DataFrame(rows)
    table.to_csv(OUT / "check_walk_back_inside.csv", index=False)
    print(table.to_string(), flush=True)


if __name__ == "__main__":
    main()
