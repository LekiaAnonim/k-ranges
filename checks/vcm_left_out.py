"""The VCM check of the measurements that step 8.1 leaves out (PLAN.md, "The VCM check"), in its local form.

Step 8.1 finds the group: the largest set of measurements that fit at one point. It gives only "in the group" or
"out". This check gives, for each measurement that is out, the relaxation Delta_e: the amount, in units of its
uncertainty u_e, by which its band must become wider so that it fits at one point together with the whole group. The
relaxations come from the vector consistency measure (VCM) of Hegde et al., eq. 4.9 (checks/vcm_equations.py, which
the check does not change), with these coefficients:
  - each measurement of the group: null coefficients (R = 0). The group must fit, |miss_e| <= u_e.
  - each measurement that is out: R_L = R_U = u_e. Thus Delta_e = max(0, |miss_e| / u_e - 1).
  - the allowed bounds of the parameters: null coefficients in run 1. In run 2, r_l = r_u = the allowed width, thus
    delta_i is the distance outside the allowed box in units of the allowed width.
The sum of the relaxations is the VCM value. A measurement with Delta_e = 0 fits together with the group.

The models are not quadratics. The check uses direct simulation, with a linear model in a trust square, as the walk
of step 8.2 does (minimal/walk_to_corners.py). These are our additions to eq. 4.9. Each round has these parts:
  1. At the current point p, direct simulation gives the misses of all measurements, and central differences give
     the slopes S. The linear model of measurement e is M_e(x) = miss_e + S_e (x - p).
  2. The band of a measurement of the group is u_e - margin_e, with the margin of the walk (curvature and edge
     margin). When a measurement of the group is outside its band at p, a first linear program finds the smallest
     total excess, as in the walk, and each such band becomes wider by the excess of that program. Thus p is a
     solution of the next program.
  3. Eq. 4.9 with these models and coefficients. The trust square is a set of models M(x) = x_i with null
     coefficients (|x_i - p_i| <= radius x allowed width).
  4. Direct simulation at the solution x. The check keeps x when the whole group fits there and the sum of the true
     relaxations is smaller than at p. If the group does not fit at x, bisection on the line from p to x finds the
     last point where the group fits, and the check keeps this point when its sum is smaller. The radius becomes
     two times larger after a kept step that gives at least a quarter of the decrease of the linear model, and half
     as large in all other cases.
  5. The check stops when the radius is smaller than END_TOLERANCE, or after MOST_ROUNDS rounds.

The start is the point with the smallest sum among the start point of step 8.1 and the known fitting points (where
the group fits). Run 1 starts there. Run 2 starts at the end of run 1.

What the result means:
  - Each value is from direct simulation at a point where the whole group fits. Thus the sum is an upper bound of
    the VCM: a set of relaxations that gives consistency exists. A smaller sum can exist at another point. The check
    gives no lower bound (the semidefinite program of eq. A.7 needs quadratics; see PLAN.md).
  - The relaxations are not unique. The paper shows that the 1-norm can select a measurement without an error
    (section 4.2). Thus the list is a list of sources to examine, not a list of wrong measurements.
  - The check does not change the group, a measurement or an uncertainty.

The check writes into <out>/vcm_left_out/<mechanism file stem>/: measurements.csv (one row for each measurement that
is out), bounds.csv (run 2: the parameters outside the allowed box), runs.csv (one row for each run), points.npz and
simulations.npz (every direct simulation of the check).
run (from k_ranges): python -m checks.vcm_left_out [MECHANISM]
"""
import sys
import time

import numpy as np
import pandas as pd
from scipy.optimize import linprog

from checks.vcm_equations import vector_consistency_measure
from minimal import core
from minimal import fit_test
from minimal import job
from minimal import problem as pr
from minimal import walk_to_corners

FOLDER = "vcm_left_out"
FITTING_POINTS = "gate_cut_boxes_new_part"                 # the folder of the known fitting points
FIRST_RADIUS = walk_to_corners.FIRST_RADIUS
END_TOLERANCE = walk_to_corners.END_TOLERANCE
EDGE_MARGIN = walk_to_corners.EDGE_MARGIN
CURVATURE_MEMORY = walk_to_corners.CURVATURE_MEMORY
MOST_ROUNDS = 20
GOOD_DECREASE = 0.25                                       # the share of the decrease of the linear model


def true_relaxations(miss, problem, out, point, relax_bounds):
    """Return Delta_e of each measurement that is out (NaN for a failed simulation) and delta_i of each parameter
    (zero when the allowed bounds cannot change)."""
    measurement = np.where(out, np.maximum(np.abs(miss) / problem.u - 1.0, 0.0), 0.0)
    outside = np.maximum(problem.low - point, 0.0) + np.maximum(point - problem.high, 0.0)
    parameter = outside / problem.width if relax_bounds else np.zeros(len(point))
    return measurement, parameter


def total(miss, problem, out, counted, point, relax_bounds):
    """Return the sum of the true relaxations of the counted measurements and of the parameters, or inf when a
    counted measurement has a failed simulation."""
    measurement, parameter = true_relaxations(miss, problem, out, point, relax_bounds)
    if np.any(np.isnan(measurement[counted])):
        return np.inf
    return float(measurement[counted].sum() + parameter.sum())


def group_fits(miss, problem, group):
    """Return True when every measurement of the group fits at the point of miss."""
    return bool(np.all(np.abs(miss[group]) <= problem.u[group]))


def smallest_group_excess(miss, S, band, problem_u, group, step_low, step_high):
    """Return the excess of each measurement of the group after the first program (item 2 of the module docstring):
    the smallest total excess sum e_g / u_g with |miss_g + S_g s| <= band_g + e_g and 0 <= e_g <= the excess at p."""
    rows = np.flatnonzero(group)
    excess_at_p = np.maximum(np.abs(miss[rows]) - band[rows], 0.0)
    if not excess_at_p.any():
        return np.zeros(len(rows))
    m, n = len(rows), S.shape[1]
    A_ub = np.block([[S[rows], -np.eye(m)], [-S[rows], -np.eye(m)]])
    b_ub = np.concatenate([band[rows] - miss[rows], band[rows] + miss[rows]])
    weights = np.concatenate([np.zeros(n), 1.0 / problem_u[rows]])
    bounds = list(zip(step_low, step_high)) + list(zip(np.zeros(m), excess_at_p))
    result = linprog(weights, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
    if not result.success:
        raise RuntimeError(result.message)
    return result.x[n:] * (1 + 1e-6) + 1e-9          # the small addition is for the tolerance of HiGHS


def vcm_step(problem, miss, S, p, group, out, counted, band, radius, relax_bounds):
    """Return the solution x of eq. 4.9 with the linear models at p (items 2 and 3 of the module docstring) and its
    value."""
    half = radius * problem.width
    step_low, step_high = np.maximum(problem.low - p, -half), np.minimum(problem.high - p, half)
    if relax_bounds:
        step_low, step_high = -half, half
    excess = smallest_group_excess(miss, S, band, problem.u, group, step_low, step_high)
    group_band = band[group] + excess
    in_group, in_out = np.flatnonzero(group), np.flatnonzero(out & counted)
    n = len(p)
    c = np.concatenate([miss[in_group] - S[in_group] @ p, miss[in_out] - S[in_out] @ p, np.zeros(n)])
    G = np.vstack([S[in_group], S[in_out], np.eye(n)])
    L = np.concatenate([-group_band, -problem.u[in_out], p - half])
    U = np.concatenate([group_band, problem.u[in_out], p + half])
    R = np.concatenate([np.zeros(len(in_group)), problem.u[in_out], np.zeros(n)])
    r = problem.width if relax_bounds else np.zeros(n)
    result = vector_consistency_measure(c, G, L, U, R, R, problem.low, problem.high, r, r)
    return result["x"], result["value"]


def last_point_where_group_fits(pool, problem, group, p, step):
    """Return the last point on the line from p (where the group fits) to p + step (where it does not) where the group
    fits, by bisection to END_TOLERANCE of the allowed width, with the misses of all measurements there (None when no
    point after p fits), and the direct simulations."""
    inside, outside, miss_inside, simulations = 0.0, 1.0, None, 0
    while np.max(np.abs((outside - inside) * step) / problem.width) > END_TOLERANCE:
        middle = (inside + outside) / 2
        miss = pr.misses(pool, problem, p + middle * step)[0]
        simulations += len(miss)
        if group_fits(miss, problem, group):
            inside, miss_inside = middle, miss
        else:
            outside = middle
    return p + inside * step, miss_inside, simulations


def local_vcm(pool, problem, group, counted, start, start_miss, relax_bounds, report):
    """Return the end point of one run (items 1 to 5 of the module docstring), the misses there, the rounds, the
    direct simulations and the reason for the stop."""
    out = ~group
    p, miss, S = start.copy(), start_miss, None
    value = total(miss, problem, out, counted, p, relax_bounds)
    radius, simulations = FIRST_RADIUS, 0
    curvature = np.zeros(len(miss))
    for rounds in range(1, MOST_ROUNDS + 1):
        if S is None:
            S = pr.central_slopes(pool, problem, p)
            simulations += 2 * S.size
            usable = np.isfinite(miss) & np.all(np.isfinite(S), axis=1)
            if not usable[group].all():
                raise RuntimeError("a measurement of the group has a failed simulation at a kept point")
            in_model = counted & usable
        margin = np.maximum(curvature * radius ** 2, EDGE_MARGIN * problem.u * radius / FIRST_RADIUS)
        x, predicted = vcm_step(problem, np.where(usable, miss, 0.0), np.where(usable[:, None], S, 0.0), p, group,
                                out, in_model, problem.u - margin, radius, relax_bounds)
        step = x - p
        size = np.max(np.abs(step) / problem.width)
        if size < END_TOLERANCE:
            radius /= 2
            report(f"round {rounds}: no step to test, sum {value:.4f}, radius {radius:.5f}")
            if radius < END_TOLERANCE:
                return p, miss, rounds, simulations, "the trust square is smaller than END_TOLERANCE"
            continue
        trial = pr.misses(pool, problem, x)[0]
        simulations += len(trial)
        error = np.abs(trial - (miss + S @ step))
        curvature = np.fmax(CURVATURE_MEMORY * curvature, error / size ** 2)
        kept_point, kept_miss, kind = None, None, "rejected"
        if group_fits(trial, problem, group):
            kept_point, kept_miss, kind = x, trial, "fits"
        else:
            last_point, last_miss, count = last_point_where_group_fits(pool, problem, group, p, step)
            simulations += count
            if last_miss is not None:
                kept_point, kept_miss, kind = last_point, last_miss, "part of the step"
        new_value = np.inf if kept_point is None else total(kept_miss, problem, out, counted, kept_point,
                                                            relax_bounds)
        if new_value < value:
            decrease, promised = value - new_value, max(value - predicted, 1e-12)
            p, miss, S = kept_point, kept_miss, None
            radius = 2 * radius if decrease >= GOOD_DECREASE * promised and kind == "fits" else radius / 2
            value = new_value
            outcome = f"kept ({kind}), decrease {decrease:.4f} of {promised:.4f} in the linear model"
        else:
            radius /= 2
            outcome = f"not kept ({kind}; sum there {new_value:.4f})"
        report(f"round {rounds}: step {size:.5f} of the width, linear model {predicted:.4f}; {outcome}; sum "
               f"{value:.4f}, radius {radius:.5f}, {simulations} simulations")
        if radius < END_TOLERANCE:
            return p, miss, rounds, simulations, "the trust square is smaller than END_TOLERANCE"
    return p, miss, rounds, simulations, f"{MOST_ROUNDS} rounds"


def main(name):
    out_folder = job.OUT
    saved = np.load(out_folder / f"{core.core_file(name).stem}_group.npz")
    problem = pr.problem_of(name, saved["parameter_rows"], saved["measurement_rows"])
    group = saved["group"].astype(bool)
    out = ~group
    folder = out_folder / FOLDER / problem.stem
    folder.mkdir(parents=True, exist_ok=True)
    known = np.load(out_folder / FITTING_POINTS / problem.stem / "fitting.npz")["point"]
    print(f"{name}: {len(problem.rows)} active parameters, {group.sum()} measurements in the group, {out.sum()} out; "
          f"{len(known)} known fitting points", flush=True)
    began = time.perf_counter()
    with fit_test.simulation_pool() as pool, pr.recording() as record:
        candidates = np.vstack([saved["start"], known])
        misses = np.vstack([saved["miss"][None, :], pr.misses(pool, problem, known)])
        fits = np.array([group_fits(m, problem, group) for m in misses])
        counted = out & np.isfinite(saved["miss"])
        sums = np.array([total(m, problem, out, counted, c, False) if f else np.inf
                         for m, c, f in zip(misses, candidates, fits)])
        best = int(np.argmin(sums))
        print(f"start: the step 8.1 point has sum {sums[0]:.3f}; {fits[1:].sum()} of {len(known)} known fitting "
              f"points fit; their sums go from {np.min(sums[1:]):.3f} to {np.max(sums[1:][np.isfinite(sums[1:])]):.3f}"
              f"; the start is candidate {best} with {sums[best]:.3f}", flush=True)
        results, run_rows = {}, []
        start, start_miss = candidates[best], misses[best]
        for run, relax_bounds in ((1, False), (2, True)):
            run_began = time.perf_counter()
            point, miss, rounds, simulations, reason = local_vcm(
                pool, problem, group, counted, start, start_miss, relax_bounds,
                lambda text, run=run: print(f"run {run}: {text}", flush=True))
            results[run] = (point, miss)
            measurement, parameter = true_relaxations(miss, problem, out, point, relax_bounds)
            run_rows.append({"run": run, "allowed_bounds_can_change": relax_bounds,
                             "sum_at_start": total(start_miss, problem, out, counted, start, relax_bounds),
                             "sum_at_end": total(miss, problem, out, counted, point, relax_bounds),
                             "measurement_sum": float(measurement[counted].sum()),
                             "parameter_sum": float(parameter.sum()),
                             "out_that_fit_at_end": int(np.sum(out & counted & (measurement == 0))),
                             "group_fits_at_end": group_fits(miss, problem, group),
                             "rounds": rounds, "simulations": simulations, "reason": reason,
                             "seconds": time.perf_counter() - run_began})
            print(pd.Series(run_rows[-1]).to_string(), flush=True)
            start, start_miss = point, miss
        points, all_misses, calls = record.arrays(len(problem.rows), len(problem.u))
    np.savez(folder / "simulations.npz", point=points, miss=all_misses, call=calls,
             measurement_rows=problem.measurements.index.to_numpy())
    np.savez(folder / "points.npz", start=candidates[best], start_miss=misses[best], run_1=results[1][0],
             run_1_miss=results[1][1], run_2=results[2][0], run_2_miss=results[2][1], group=group)

    m = problem.measurements
    rows = []
    for e in np.flatnonzero(out):
        rows.append({"measurement_row": m.index[e], "source": m.source.iloc[e], "file": m.file.iloc[e],
                     "temperature_K": m.temperature_K.iloc[e], "pressure_atm": m.pressure_Pa.iloc[e] / 101325.0,
                     "mixture": m.mixture.iloc[e], "u": problem.u[e],
                     "miss_over_u_at_start": misses[best][e] / problem.u[e],
                     "relaxation_run_1": max(abs(results[1][1][e]) / problem.u[e] - 1.0, 0.0),
                     "miss_over_u_run_1": results[1][1][e] / problem.u[e],
                     "relaxation_run_2": max(abs(results[2][1][e]) / problem.u[e] - 1.0, 0.0),
                     "miss_over_u_run_2": results[2][1][e] / problem.u[e]})
    table = pd.DataFrame(rows).sort_values("relaxation_run_1", ascending=False)
    table.to_csv(folder / "measurements.csv", index=False, float_format=core.FULL_PRECISION)
    point = results[2][0]
    bounds = pd.DataFrame({"parameter_row": problem.rows, "key": problem.parameters.key[problem.rows].to_numpy(),
                           "kind": problem.kinds, "allowed_low": problem.low, "allowed_high": problem.high,
                           "run_1": results[1][0], "run_2": point,
                           "outside_over_allowed_width": (np.maximum(problem.low - point, 0.0)
                                                          + np.maximum(point - problem.high, 0.0)) / problem.width})
    bounds.to_csv(folder / "bounds.csv", index=False, float_format=core.FULL_PRECISION)
    pd.DataFrame(run_rows).to_csv(folder / "runs.csv", index=False, float_format=core.FULL_PRECISION)
    print(pd.DataFrame(run_rows).to_string(), flush=True)
    print(f"by source (run 1): measurements out, out that fit at the end, sum of relaxations", flush=True)
    print(table.groupby("source").agg(out=("relaxation_run_1", "size"),
                                      fit_at_end=("relaxation_run_1", lambda v: int((v == 0).sum())),
                                      relaxation_sum=("relaxation_run_1", "sum"))
          .sort_values("relaxation_sum", ascending=False).to_string(), flush=True)
    print(f"total time {time.perf_counter() - began:.0f} s; {len(points)} points simulated", flush=True)


if __name__ == "__main__":
    try:
        main(sys.argv[1] if len(sys.argv) > 1 else "GRI-Mech 3.0")
    finally:
        fit_test.close_pool()
