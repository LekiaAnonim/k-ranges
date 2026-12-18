"""Find the combinations of parameters that the measurements fix, and the combinations that they leave open.

A trade-off is a set of parameters that can change together while every measurement still fits: one parameter goes up,
another goes down (or up), and the delays stay inside their uncertainties. A trade-off can have two parameters or
more. This script finds all of them in one calculation, without a search pair by pair.

The units. A point p has 17 active parameters. x_j = (p_j - start_j) / width_j is the move of parameter j as a fraction
of its allowed width. r_i = miss_i / u_i is the miss of measurement i in uncertainties; measurement i fits when
|r_i| <= 1.

The calculation.
1. The scaled slopes are A_ij = (d miss_i / d p_j) * width_j / u_i, from the central-difference slopes at the start
   point of step 8.2. A_ij is the change of r_i when parameter j moves by its full allowed width.
2. The singular value decomposition A = U diag(sigma) V^T gives 17 directions v_m (the rows of V^T). Each direction is a
   combination of parameters: a move x = t v_m, with |v_m| = 1, changes parameter j by t (v_m)_j widths. The move
   changes r by t A v_m, and |A v_m| = sigma_m. A large sigma_m means that a small move along v_m takes measurements
   out of their uncertainty: the measurements fix this combination. A small sigma_m means that the measurements leave
   the combination open. The members of a combination are the parameters with a large |(v_m)_j|. A pair trade-off is
   a combination with two large members, and a larger trade-off has more.
3. The known spread of a direction is the range of x . v_m over the known points of F (the start point, the tested
   points of the walks that fit, and the corners). It is the real spread of F along v_m, without the linear model,
   but only as far as the walks went. The two known points at the ends of this range are the end points of the
   direction; experiment_search.py uses them.
4. The alone range of a parameter k is its range in the linear model from the start point when the other 16
   parameters stay at the start point: the range of t where |r_i(start) + t A_ik| <= 1 for every measurement, inside
   the allowed range. experiment_search.py checks its ends by direct simulation. Every known point of F has a
   measurement within 1.3 % of its uncertainty limit, thus F is thin and the alone range is small from every known
   point, not only from the start point.
5. The verified width of a parameter is its range in step 9, where the other parameters can move. The ratio
   verified / alone shows how much of the verified range comes from moves together with other parameters.

Result: results/tradeoffs/GRI-Mech_3.0_combinations.npz and GRI-Mech_3.0_combinations.csv.
Run: python -m tradeoffs.combinations   (from k_ranges; no simulation)
"""
import numpy as np
import pandas as pd
import yaml

from checks.check_feasible_set_convex import known_points
from minimal import job, walk_to_corners
from minimal import parameter_space as space

MECHANISM = "GRI-Mech 3.0"
NEW_WALK = job.RESULTS / "minimal_new_walk"
OUT = job.RESULTS / "tradeoffs"
LISTED_MEMBERS = 4                 # the csv lists this many members of each direction, the largest first


def walk_run():
    """Return the largest number of rounds of a walk and a short description of the run whose results are in NEW_WALK.
    Both come from the job file that the run saved next to its results (executor mpi: the cluster)."""
    settings = yaml.safe_load((NEW_WALK / "job.yaml").read_text())
    rounds = int(settings["walk"]["most_rounds"])
    place = "cluster" if settings["executor"] == "mpi" else "laptop"
    return rounds, f"{place} run of steps 8.2 and 9 ({rounds} rounds per walk)"


def alone_range(r0, a, lowest, highest):
    """Return the range (t_low, t_high) of t where |r0_i + t a_i| <= 1 for every measurement i, inside
    [lowest, highest]. r0 is r at the start point and a is the column of A of one parameter."""
    t_low, t_high = lowest, highest
    up, down = a > 0, a < 0
    if up.any():
        t_high = min(t_high, np.min((1 - r0[up]) / a[up]))
        t_low = max(t_low, np.max((-1 - r0[up]) / a[up]))
    if down.any():
        t_high = min(t_high, np.min((-1 - r0[down]) / a[down]))
        t_low = max(t_low, np.max((1 - r0[down]) / a[down]))
    return t_low, t_high


def known_points_with_misses(problem, saved_start):
    """Return the known points of F (the start point, the tested points of the walks that fit and the corners that
    fit), each one time, and the misses of the group at each of them. The selection of the tested points is the same
    as in checks/check_feasible_set_convex.py: only points that a call simulated alone, because a call with several
    points made the slopes."""
    points, misses = [saved_start["start"]], [saved_start["start_miss"]]
    for k in range(len(problem.rows)):
        for side in ("low", "high"):
            walk = np.load(NEW_WALK / f"{problem.stem}_walks" / f"parameter_{k}_{side}.npz")
            calls = walk["call"]
            single = [c for c in np.unique(calls) if np.sum(calls == c) == 1]
            index = np.array([np.flatnonzero(calls == c)[0] for c in single], dtype=int)
            fits = np.nanmax(np.abs(walk["misses"][index]) / problem.u, axis=1) <= 1
            points.extend(walk["points"][index][fits])
            misses.extend(walk["misses"][index][fits])
            if np.nanmax(np.abs(walk["corner_miss"]) / problem.u) <= 1:
                points.append(walk["corner"])
                misses.append(walk["corner_miss"])
    _, first = np.unique(np.array(points), axis=0, return_index=True)
    first = np.sort(first)
    return np.array(points)[first], np.array(misses)[first]


def load(mechanism=MECHANISM):
    """Return the problem of the group, the start point, the slopes and the misses at the start point, the known
    points of F (each one time, in parameter units) and the misses of the group at them."""
    problem, start = walk_to_corners.group_problem(mechanism, NEW_WALK)
    saved_start = np.load(NEW_WALK / f"{problem.stem}_walks" / "start.npz")
    known, known_miss = known_points_with_misses(problem, saved_start)
    assert len(known) == len(np.unique(np.vstack(known_points(problem, start)), axis=0))
    return problem, start, saved_start["start_slopes"], saved_start["start_miss"], known, known_miss


def main():
    OUT.mkdir(exist_ok=True)
    problem, start, slopes, start_miss, known, known_miss = load()
    width, u, rows = problem.width, problem.u, problem.rows
    scaled = slopes * width[None, :] / u[:, None]
    _, sigma, directions = np.linalg.svd(scaled, full_matrices=False)
    largest = np.argmax(np.abs(directions), axis=1)
    directions *= np.sign(directions[np.arange(len(sigma)), largest])[:, None]   # the largest member is positive

    known_x = (known - start) / width
    projections = known_x @ directions.T
    spread = projections.max(axis=0) - projections.min(axis=0)
    lowest_end, highest_end = np.argmin(projections, axis=0), np.argmax(projections, axis=0)
    end_points = np.stack([known[lowest_end], known[highest_end]], axis=1)
    end_misses = np.stack([known_miss[lowest_end], known_miss[highest_end]], axis=1)

    lowest, highest = (problem.low - start) / width, (problem.high - start) / width
    alone = np.array([alone_range(start_miss / u, scaled[:, k], lowest[k], highest[k]) for k in range(len(rows))])
    verified_points = (np.load(NEW_WALK / f"{problem.stem}_verified_points.npz")["point"] - start) / width
    verified_width = verified_points.max(axis=0) - verified_points.min(axis=0)
    depth = np.nanmax(np.abs(start_miss) / u)

    parameters = pd.read_csv(space.OUT / "parameters.csv").loc[rows]
    np.savez(OUT / f"{problem.stem}_combinations.npz", rows=rows, kinds=parameters.kind.to_numpy(),
             keys=parameters.key.to_numpy(), anchors=parameters.anchor_K.to_numpy(), start=start, width=width,
             scaled_slopes=scaled, sigma=sigma, directions=directions, known_spread=spread,
             direction_end_points=end_points, direction_end_misses=end_misses, alone=alone, verified_width=verified_width, known=known,
             known_miss=known_miss)
    table = []
    for m, v in enumerate(directions):
        members = np.argsort(-np.abs(v))[:LISTED_MEMBERS]
        table.append({"direction": m, "sigma": sigma[m], "known_spread": spread[m],
                      "members": "; ".join(f"{v[j]:+.2f} x row {rows[j]}" for j in members)})
    pd.DataFrame(table).to_csv(OUT / f"{problem.stem}_combinations.csv", index=False, float_format="%.5g")

    print(f"{MECHANISM}: {len(rows)} parameters, {len(u)} measurements, {len(known)} known points of F; largest "
          f"|miss| / u at the start point {depth:.4f}")
    print("direction   sigma   known spread  members (moves in fractions of the allowed width)")
    for row in table:
        print(f"{row['direction']:9d}  {row['sigma']:7.2f}  {row['known_spread']:12.4f}  {row['members']}")
    print("\nrow  alone width  verified width  verified / alone")
    for k in range(len(rows)):
        alone_width = alone[k, 1] - alone[k, 0]
        print(f"{rows[k]:3d}  {alone_width:11.5f}  {verified_width[k]:14.4f}  {verified_width[k] / alone_width:16.1f}")


if __name__ == "__main__":
    main()
