"""The walk along a direction: the largest value of a linear function c @ p in the feasible set F of the group.

walk_to_corners.py finds, for each active parameter k, the lowest and the highest p_k in F. These are the ends of F
along the axes of the parameters. A quantity that is a linear function c @ p of several parameters has its own ends in
F, and the corners of the axes do not give them. Example: the apparent activation energy of a rate between two of its
anchors T_1 < T_2 is

    Ea = R (p_2 - p_1) / (1 / T_1 - 1 / T_2),

where p_1 and p_2 are ln k of the rate at the two anchors. Its largest value in F is the largest c @ p, with c = e_2 - e_1
(activation_energy_direction).

The walk is the walk of walk_to_corners.py, with c @ s in the place of s_k:
  - the second linear program makes c @ s as large as possible, in the place of moving p_k to its side;
  - a step never makes c @ p smaller (c @ s >= 0);
  - a step moves the function when c @ s >= END_TOLERANCE x sum_j |c_j| (allowed width of parameter j).
The first program, the margins, the bisection and the radius are those of walk_to_corners.py. Each point where the walk
moves fits in direct simulation, thus the end is a point of F, and its c @ p is an inner bound of the largest c @ p.

The walk starts at the known point of F with the largest c @ p. The known points are the verified points of step 9
(<out>/<mechanism>_verified_points.npz): the start point and the corners of the walks.

At the end, direct simulation gives the slopes S there (central differences), and one more linear program gives the
measurements that hold the end (holding_measurements). It makes c @ s as large as possible with |miss_i + S_i s| <= u_i
for each measurement of the group and p + s in the allowed box, without a trust square. The dual value of the band of
measurement i is the change of this largest c @ s when u_i becomes larger by one unit. A measurement whose dual value is
not zero holds the end in the linear model: the end cannot move further unless that measurement moves outside its
uncertainty. The linear program is a model, thus its largest c @ s is a prediction and not a point of F.

Two options support the removal test. --without gives measurement rows (of results/measurements.csv) that leave the
group, and --begin-file gives the result file of an earlier walk, whose end becomes the start. The end of an earlier
walk fits the whole group, thus it also fits the smaller group, and its misses need no new simulation. A walk without
some measurements shows by direct simulation how far the function goes when these measurements do not count.

This module changes no file of the other steps. It writes <out>/<mechanism>_directions/<name>.npz with every direct
simulation of the walk, the end, and the result of holding_measurements.

run (from k_ranges): python -m minimal.direction_walk JOB_FILE
    with the mechanism in run.selected_mechanisms (the first one), and the rate in the options:
    --key "H + H2O2 <=> H2 + HO2" --kind "ln k" --low-anchor 1000 --high-anchor 1437.25
"""
import os
import sys

if __name__ == "__main__" and len(sys.argv) > 1 and not sys.argv[1].startswith("-"):
    # job.py reads the job file when it is imported, thus the path must be in the environment first
    os.environ["K_RANGES_JOB"] = os.path.abspath(sys.argv[1])

import argparse
import time

import numpy as np
import pandas as pd

from minimal import core
from minimal import fit_test
from minimal import job
from minimal import problem as pr
from minimal import priors as prior_laws
from minimal import walk_to_corners as wc

GAS_CONSTANT_KCAL = 1.987204e-3          # kcal / (mol K)
ANCHOR_MATCH_K = 0.5                     # an anchor temperature of the options matches a parameter within this many K


def activation_energy_direction(problem, key, kind, low_anchor, high_anchor):
    """Return the direction c (one value per active parameter) and the factor f with Ea = f x (c @ p) in kcal/mol, for
    the rate key and kind between the anchors low_anchor < high_anchor (in K). Both anchors must be active
    parameters of the problem."""
    table = problem.parameters.loc[problem.rows]
    def index_of(anchor):
        found = np.flatnonzero((table.key.to_numpy() == key) & (table.kind.to_numpy() == kind)
                               & (np.abs(table.anchor_K.to_numpy() - anchor) <= ANCHOR_MATCH_K))
        if len(found) != 1:
            raise SystemExit(f"{key}, {kind} at {anchor} K is not one active parameter of {problem.name}")
        return int(found[0])
    low, high = index_of(low_anchor), index_of(high_anchor)
    direction = np.zeros(len(problem.rows))
    direction[high], direction[low] = 1.0, -1.0
    t_low, t_high = float(table.anchor_K.iloc[low]), float(table.anchor_K.iloc[high])
    return direction, GAS_CONSTANT_KCAL / (1 / t_low - 1 / t_high)


def direction_step(problem, miss, S, p, direction, radius, margin):
    """Return the step of the two linear programs and the total excess at p and of the step in the linear model, as
    walk_to_corners.corner_step does, but the second program makes direction @ s as large as possible, and every
    step has direction @ s >= 0."""
    n, m = len(p), len(miss)
    band = problem.u - margin
    excess_at_p = np.maximum(np.abs(miss) - band, 0.0)
    half = radius * problem.width
    lowest, highest = np.maximum(problem.low - p, -half), np.minimum(problem.high - p, half)
    bounds = list(zip(lowest, highest)) + list(zip(np.zeros(m), excess_at_p))
    # the unknowns are (s, e); |miss + S s| <= band + e, -direction @ s <= 0 and the rows of the priors
    G, b = prior_laws.step_rows(problem, p)
    A_ub = np.block([[S, -np.eye(m)], [-S, -np.eye(m)], [-direction[None, :], np.zeros((1, m))],
                     [G, np.zeros((len(b), m))]])
    b_ub = np.concatenate([band - miss, band + miss, [0.0], b])
    excess_weights = np.concatenate([np.zeros(n), 1 / problem.u])
    total_at_p = float(excess_weights[n:] @ excess_at_p)
    first = None
    if total_at_p > 0:
        first = wc.solved(excess_weights, A_ub, b_ub, bounds)
        smallest = first.fun
        A_ub = np.vstack([A_ub, excess_weights])
        b_ub = np.append(b_ub, smallest + 1e-6 * (1 + smallest))
    objective = np.concatenate([-direction, np.zeros(m)])
    try:
        x = wc.solved(objective, A_ub, b_ub, bounds).x
    except RuntimeError:
        if first is None:
            raise
        # as in walk_to_corners.corner_step: a looser bound on the total excess, then the step of the first program
        b_ub[-1] = smallest + 1e-4 * (1 + smallest)
        try:
            x = wc.solved(objective, A_ub, b_ub, bounds).x
        except RuntimeError:
            x = first.x
    return x[:n], total_at_p, float(excess_weights @ x)


def walk_along(pool, problem, start, start_miss, direction, report=None):
    """Walk from start (a point of F) in the direction that makes direction @ p larger, until the walk stops (the
    conditions of walk_to_corners.walk). Return the end, the misses of the group there, the rounds, the direct
    simulations and the reason for the stop."""
    p, miss, S = start.copy(), start_miss, None
    radius, simulations = wc.FIRST_RADIUS, 0
    curvature = np.zeros(len(miss))
    scale = float(np.abs(direction) @ problem.width)
    for rounds in range(1, wc.MOST_ROUNDS + 1):
        if S is None:
            S = pr.central_slopes(pool, problem, p)
            simulations += 2 * S.size
        margin = np.maximum(curvature * radius ** 2, wc.EDGE_MARGIN * problem.u * radius / wc.FIRST_RADIUS)
        step, excess_at_p, excess_of_step = direction_step(problem, miss, S, p, direction, radius, margin)
        size = np.max(np.abs(step) / problem.width)
        moves_function = direction @ step >= wc.END_TOLERANCE * scale
        moves_inside = excess_of_step < excess_at_p - 1e-6 and size >= wc.END_TOLERANCE
        if not (moves_function or moves_inside):
            if report:
                report(f"round {rounds}: no step to test, radius {radius:.5f}")
            if not np.any(margin > 0):
                return p, miss, rounds, simulations, "the linear program cannot move the function"
            radius /= 2
            if radius < wc.END_TOLERANCE:
                return p, miss, rounds, simulations, "the trust square is smaller than END_TOLERANCE"
            continue
        trial_miss = pr.misses(pool, problem, p + step)[0]
        simulations += len(trial_miss)
        error = np.abs(trial_miss - (miss + S @ step))
        curvature = np.fmax(wc.CURVATURE_MEMORY * curvature, error / size ** 2)
        fits = pr.fits(trial_miss, problem).all()
        kept = 1.0
        if fits:
            p, miss, S = p + step, trial_miss, None
            radius = 2 * radius if moves_function else radius / 2
        else:
            last_point, last_miss, count = wc.last_fitting_point(pool, problem, p, step)
            simulations += count
            kept = float(np.max(np.abs(last_point - p) / problem.width) / size)
            radius /= 2
            if last_miss is not None:
                p, miss, S = last_point, last_miss, None
        if report:
            report(f"round {rounds}: step {size:.5f} of the width (c @ s {direction @ step:+.5f}), total excess "
                   f"{excess_at_p:.4f} -> {excess_of_step:.4f} in the linear model, "
                   f"{'fits' if fits else f'rejected, {kept:.2f} of the step kept'}; c @ p = {direction @ p:.4f}, "
                   f"largest |miss| / u {np.max(np.abs(miss) / problem.u):.4f}, radius {radius:.5f}, "
                   f"{simulations} simulations")
        if radius < wc.END_TOLERANCE:
            return p, miss, rounds, simulations, "the trust square is smaller than END_TOLERANCE"
    return p, miss, rounds, simulations, f"{wc.MOST_ROUNDS} rounds"


def holding_measurements(problem, miss, S, p, direction):
    """Return the largest direction @ s of the linear model at p (|miss + S s| <= u, p + s in the allowed box, no
    trust square), the dual value of the band of each measurement (the change of that largest value when u_i becomes
    larger by one unit; zero when the band does not hold), the dual value of each row of the priors (the change when
    its bound h_r becomes larger by one unit) and, for each parameter, -1 or 1 when the step ends on its low or high
    allowed limit (0 otherwise)."""
    m = len(miss)
    bounds = list(zip(problem.low - p, problem.high - p))
    G, b = prior_laws.step_rows(problem, p)
    A_ub = np.vstack([S, -S, G])
    b_ub = np.concatenate([problem.u - miss, problem.u + miss, b])
    result = wc.solved(-direction, A_ub, b_ub, bounds)
    marginals = -result.ineqlin.marginals                 # the program minimises -direction @ s
    duals = marginals[:m] + marginals[m:2 * m]            # one side of a band holds at a time
    s = result.x
    at_limit = np.where(np.isclose(s, problem.low - p), -1, np.where(np.isclose(s, problem.high - p), 1, 0))
    return float(direction @ s), duals, marginals[2 * m:], at_limit


def known_points(out, problem):
    """Return the verified points of step 9 that fit and their misses."""
    saved = np.load(out / f"{problem.stem}_verified_points.npz")
    counts = saved["counts"].astype(bool)
    return saved["point"][counts], saved["miss"][counts]


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("job_file")
    parser.add_argument("--key", required=True)
    parser.add_argument("--kind", default="ln k")
    parser.add_argument("--low-anchor", type=float, required=True)
    parser.add_argument("--high-anchor", type=float, required=True)
    parser.add_argument("--name", default=None, help="the name of the result file (default: from the key)")
    parser.add_argument("--without", type=int, nargs="*", default=[],
                        help="measurement rows (of results/measurements.csv) that leave the group")
    parser.add_argument("--begin-file", default=None, help="the result file of an earlier walk; its end is the start")
    options = parser.parse_args()
    name = job.setting("run", "selected_mechanisms")[0]
    out = job.OUT
    problem, _ = wc.group_problem(name, out)
    direction, factor = activation_energy_direction(problem, options.key, options.kind, options.low_anchor,
                                                    options.high_anchor)
    points, misses = known_points(out, problem)
    if options.begin_file:
        earlier = np.load(options.begin_file)
        if not np.array_equal(earlier["measurement_rows"], problem.measurements.index.to_numpy()):
            raise SystemExit(f"{options.begin_file} has another group of measurements")
        points, misses = earlier["end"][None, :], earlier["end_miss"][None, :]
    missing = sorted(set(options.without) - set(problem.measurements.index))
    if missing:
        raise SystemExit(f"measurement rows {missing} are not in the group of {name}")
    kept = ~problem.measurements.index.isin(options.without)
    # with_measurements reads the limits of step 4 again; the limits of step 9.2 (group_problem) must stay
    low, high = problem.low, problem.high
    problem = pr.with_measurements(problem, problem.measurements.index[kept])
    problem.low, problem.high, problem.width = low, high, high - low
    misses = misses[:, kept]
    if not pr.fits(misses[0], problem).all() and options.begin_file:
        raise SystemExit("the end of the earlier walk does not fit the smaller group")
    begin = int(np.argmax(points @ direction))
    outside = (points[begin] < problem.low) | (points[begin] > problem.high)
    if outside.any():
        raise SystemExit(f"the start point is outside the allowed box at parameter rows {problem.rows[outside]}")
    if options.without:
        print(f"{name}: without measurement rows {options.without}", flush=True)
    own = problem.published
    print(f"{name}: {len(problem.rows)} active parameters, {len(problem.u)} measurements in the group", flush=True)
    print(f"{name}: Ea of {options.key} ({options.kind}) between {options.low_anchor:g} and {options.high_anchor:g} K "
          f"= {factor:.6f} x c @ p kcal/mol; own point {factor * (direction @ own):.2f}; known points "
          f"{factor * (points @ direction).min():.2f} to {factor * (points @ direction).max():.2f}; the walk begins "
          f"at known point {begin}", flush=True)
    folder = out / f"{problem.stem}_directions"
    folder.mkdir(exist_ok=True)
    stem = options.name or "".join(ch if ch.isalnum() else "_" for ch in options.key).strip("_") + "_slope"
    began = time.perf_counter()
    with fit_test.simulation_pool() as pool:
        def report(text):
            print(f"{name}:   {text}", flush=True)
        with pr.recording() as record:
            p, miss, rounds, simulations, reason = walk_along(pool, problem, points[begin], misses[begin], direction,
                                                              report)
            S = pr.central_slopes(pool, problem, p)
        walked, walked_misses, calls = record.arrays(len(problem.rows), len(problem.u))
    predicted, duals, prior_duals, at_limit = holding_measurements(problem, miss, S, p, direction)
    np.savez(folder / f"{stem}.npz", direction=direction, factor=factor, begin=points[begin], end=p, end_miss=miss,
             end_slopes=S, rounds=rounds, simulations=simulations, reason=reason, predicted=predicted, duals=duals,
             prior_duals=prior_duals, at_limit=at_limit, points=walked, misses=walked_misses, call=calls, allowed_low=problem.low,
             allowed_high=problem.high, parameter_rows=problem.rows, measurement_rows=problem.measurements.index.to_numpy())
    print(f"{name}: the end has Ea = {factor * (direction @ p):.2f} kcal/mol after {rounds} rounds and {simulations} "
          f"direct simulations ({time.perf_counter() - began:.0f} s); the walk stops because {reason}", flush=True)
    print(f"{name}: the linear model at the end predicts at most Ea = {factor * (direction @ p + predicted):.2f} "
          f"kcal/mol", flush=True)
    holding = np.flatnonzero(np.abs(duals) > 1e-9)
    order = holding[np.argsort(-np.abs(duals[holding]))]
    table = problem.measurements.iloc[order]
    for i, (_, row) in zip(order, table.iterrows()):
        print(f"{name}:   holds: {row.file} #{row['index']}, {row.temperature_K:.0f} K, "
              f"{row.pressure_Pa / 101325:.1f} atm, miss / u {miss[i] / problem.u[i]:+.4f}, dual "
              f"{factor * duals[i]:.3f} kcal/mol per unit of ln tau", flush=True)
    for r in np.flatnonzero(np.abs(prior_duals) > 1e-9):
        print(f"{name}:   holds: prior {problem.prior_rows.names[r]}, dual {factor * prior_duals[r]:.3f} kcal/mol per "
              f"unit of the bound", flush=True)
    for j in np.flatnonzero(at_limit):
        print(f"{name}:   at the allowed limit in the linear model: parameter row {problem.rows[j]} "
              f"{'low' if at_limit[j] < 0 else 'high'}", flush=True)


if __name__ == "__main__":
    main()
