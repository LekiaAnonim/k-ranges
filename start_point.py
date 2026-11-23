"""Step 8a finds, for each mechanism, the largest group of single measurements that fit together at their published
uncertainties, a start point where every measurement of the group fits, and the region where the surrogates of
step 8b must be correct.

No point of the allowed box fits all 650 measurements in any mechanism. This step changes no measurement and no
uncertainty. It finds the point of the parameters where the most measurements fit. A measurement i fits when
  |miss_i| <= u_i,
where miss_i = ln tau_sim,i - ln tau_meas,i and u_i is the measurement uncertainty (2 sigma). The measurements that
fit at this point are the group of the mechanism. Steps 9 and 10 give the ranges that fit every measurement of the
group, and the report lists each measurement outside the group with its miss. Each mechanism has its own group.

The method is sequential mixed-integer linear programming. At the current point, the misses come from direct
simulation and the sensitivities S come from forward differences (step STEP_LN or STEP_FCENT on each active
parameter). The first round uses the central sensitivities of step 7 at the published point. In each round, one
mixed-integer linear program finds a step inside a trust region of half-width `radius` (in ln k or F_cent) and
inside the allowed box, and a flag y_i (0 or 1) for each measurement. It maximises the sum of y_i with
  |miss_i + S_i . step| <= u_i + big_i (1 - y_i),
where big_i is the largest |miss_i + S_i . step| in the trust region. Thus y_i = 0 removes the condition of
measurement i. The step is kept only when direct simulation shows more measurements that fit. A kept step that fits
at least as many measurements as the program predicted makes the radius two times larger; a step that is not kept
makes it two times smaller. The search stops when no step with a radius above SMALLEST_RADIUS fits more measurements,
or after MOST_ROUNDS rounds. Each program has a time limit of MILP_SECONDS. The log gives the gap between the best
group that the solver found and its upper bound, thus a group that is possibly not the largest of the linear model is
visible.

Then the start point moves to the middle of the group. A linear program at the last point maximises the smallest
margin t with |miss_i + S_i . step| <= u_i (1 - t) for each measurement of the group, inside the last trust region.
The middle replaces the last point only when direct simulation shows that every measurement of the group still
fits. Thus a small error of the linear model at the edge of the group does not move a measurement out of the group.

The region of step 8b, for each active parameter, is its lowest and its highest value with |miss_i + S_i . step| <=
u_i for every measurement of the group (one linear program for each end, with S at the start point). This range is
made REGION_FACTOR wider about its middle and is cut to the allowed box. ridge_region gives the same in the
directions of the singular value decomposition of S.
A test on the laptop uses the same code on a smaller problem: a larger active limit gives fewer active parameters,
and the other parameters stay at their published values.
Run sensitivities.py first. This step writes <out>/state_<mechanism>.npz after each round (a stopped run continues
from it; a finished search is not done again), <out>/sensitivities_<mechanism>.npz (S at the last point of the
search and at the start point), <out>/start_point.csv (the start point of each mechanism), <out>/group.csv (for each
measurement and mechanism: in the group or not, and the miss at the start point), <out>/region.csv (the axis-aligned
region of each active parameter) and <out>/ridge_<mechanism>.npz (the ridge-aligned region, see ridge_region).
usage: python start_point.py [MECHANISM ...] [--active-limit L] [--out DIR]
       defaults: every mechanism, sensitivities.ACTIVE_LIMIT, results/start_point
       test:     python start_point.py --active-limit 5 --out results/start_point_test
"""
import argparse
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from scipy.sparse import csr_matrix, diags, hstack

import core
import fit_test
import parameter_space as space
import sensitivities as sens

OUT = core.HERE / "results" / "start_point"
STEP_LN = 0.05
STEP_FCENT = 0.02
FIRST_RADIUS = 0.3
LARGEST_RADIUS = 1.0
SMALLEST_RADIUS = 0.01
MOST_ROUNDS = 8
MILP_SECONDS = 300
REGION_FACTOR = 1.5
FULL_PRECISION = "%.17g"                # the csv files keep every digit, thus a new simulation uses the same point


def active_rows(name, limit):
    """Return the rows (of the parameters table) of the active parameters of a mechanism, in the order of step 7."""
    screening = pd.read_csv(sens.OUT / f"{core.core_file(name).stem}_screening.csv")
    return screening.parameter_row[screening.largest_linear_change > limit].to_numpy()


def ln_delays(pool, name, points, measurements):
    """Simulate every measurement at each point (a list of Series) and return ln tau (points x measurements)."""
    chunks = np.array_split(measurements.index.to_numpy(), fit_test.WORKERS)
    tasks = [(k, measurements.loc[chunk]) for k in range(len(points)) for chunk in chunks]
    result = np.full((len(points), len(measurements)), np.nan)
    position = {row: j for j, row in enumerate(measurements.index)}
    for (k, _), part in zip(tasks, pool.map(fit_test.simulate_rows, [name] * len(tasks),
                                            [points[k] for k, _ in tasks], [rows for _, rows in tasks])):
        for r in part:
            result[k, position[r["row"]]] = np.log(r["simulated_s"])
    return result


def point_of(parameters, name, rows, values):
    """Return the full point of a mechanism: its published values, with the active parameters (rows) at values."""
    point = parameters.loc[parameters[name].notna(), name].copy()
    point[rows] = values
    return point


def forward_sensitivities(pool, name, point, rows, kinds, base, measurements):
    """Return S (measurements x active parameters) by forward differences at a point; base is ln tau at the point."""
    steps = np.where(kinds == "F_cent", STEP_FCENT, STEP_LN)
    moved = []
    for row, step in zip(rows, steps):
        p = point.copy()
        p[row] += step
        moved.append(p)
    return ((ln_delays(pool, name, moved, measurements) - base[None, :]) / steps[:, None]).T


def fits(misses, u):
    """Return a flag for each measurement: True when it fits its measurement uncertainty. A failed simulation (nan)
    does not fit."""
    with np.errstate(invalid="ignore"):
        return np.abs(misses) <= u


def largest_group(miss, S, u, low, high, radius):
    """Solve the mixed-integer linear program of one round: maximise the number of measurements with
    |miss_i + S_i . step| <= u_i, the step inside [max(low, -radius), min(high, radius)]. A measurement without a
    simulation (nan) cannot be in the group. Return the step, the flags of the predicted group, the predicted number
    and the relative gap between this number and the upper bound of the solver."""
    count, n = S.shape
    simulated = np.isfinite(miss)
    miss = np.where(simulated, miss, 0.0)
    step_low, step_high = np.maximum(low, -radius), np.minimum(high, radius)
    big = np.abs(miss) + np.abs(S) @ np.maximum(np.abs(step_low), np.abs(step_high))
    relax = diags(big)
    constraints = [LinearConstraint(hstack([csr_matrix(S), relax]).tocsr(), -np.inf, u - miss + big),
                   LinearConstraint(hstack([csr_matrix(-S), relax]).tocsr(), -np.inf, u + miss + big)]
    result = milp(np.r_[np.zeros(n), -np.ones(count)], constraints=constraints,
                  integrality=np.r_[np.zeros(n), np.ones(count)],
                  bounds=Bounds(np.r_[step_low, np.zeros(count)], np.r_[step_high, simulated.astype(float)]),
                  options={"time_limit": MILP_SECONDS})
    if result.x is None:
        raise RuntimeError(result.message)
    group = result.x[n:] > 0.5
    gap = float(result.mip_gap) if getattr(result, "mip_gap", None) is not None else float("nan")
    return result.x[:n], group, int(group.sum()), gap


def middle_of_group(miss, S, u, low, high):
    """Return the step that maximises the smallest margin t with |miss_i + S_i . step| <= u_i (1 - t) for each row,
    the step inside [low, high], and t. Call it with the rows of the group only."""
    n = S.shape[1]
    a_ub = np.vstack([np.hstack([S, u[:, None]]), np.hstack([-S, u[:, None]])])
    b_ub = np.concatenate([u - miss, u + miss])
    result = linprog(np.r_[np.zeros(n), -1.0], A_ub=a_ub, b_ub=b_ub, bounds=list(zip(low, high)) + [(None, 1.0)],
                     method="highs")
    if not result.success:
        raise RuntimeError(result.message)
    return result.x[:n], float(result.x[n])


def group_extents(miss, S, u, low, high, directions):
    """Return the lowest and the highest value of directions @ step with |miss_i + S_i . step| <= u_i for each row,
    inside the allowed box (one linear program for each end). Call it with the rows of the group only."""
    a_ub = np.vstack([S, -S])
    b_ub = np.concatenate([u - miss, u + miss])
    ends = np.empty((len(directions), 2))
    for k, c in enumerate(directions):
        for column, sign in ((0, 1), (1, -1)):
            result = linprog(sign * c, A_ub=a_ub, b_ub=b_ub, bounds=list(zip(low, high)), method="highs")
            if not result.success:
                raise RuntimeError(result.message)
            ends[k, column] = sign * result.fun
    return ends


def widened(ends):
    """Return the low and the high end of each range (rows: low, high), made REGION_FACTOR wider about its middle."""
    middle, half = ends.mean(axis=1), REGION_FACTOR * (ends[:, 1] - ends[:, 0]) / 2
    return middle - half, middle + half


def region(miss, S, u, low, high):
    """Return the low and the high end of the axis-aligned region of step 8b for each active parameter, and the
    linear range of the group that gives it (all as steps from the start point; rows of the group only)."""
    ends = group_extents(miss, S, u, low, high, np.eye(S.shape[1]))
    wide_low, wide_high = widened(ends)
    return np.maximum(low, wide_low), np.minimum(high, wide_high), ends[:, 0], ends[:, 1]


def ridge_region(miss, S, u, low, high):
    """Return the ridge-aligned region of step 8b: the directions (rows of Vt), their singular values, and the low
    and the high end of z = Vt (step / width) along each direction, with width the allowed width of each parameter.
    The directions come from the singular value decomposition of S scaled to measurement uncertainties per allowed
    width: a direction with a large singular value is stiff (the data see it), and one with a small value is sloppy.
    Along each direction, the extent is the linear range of the group, made REGION_FACTOR wider. The region is not
    cut to the allowed box here; step 8b keeps only the samples inside the box. Call it with the rows of the group."""
    width = high - low
    _, singular, Vt = np.linalg.svd((S / u[:, None]) * width[None, :], full_matrices=False)
    directions = Vt / width[None, :]                                    # z_k = directions[k] @ step
    z_low, z_high = widened(group_extents(miss, S, u, low, high, directions))
    return Vt, singular, z_low, z_high


def sensitivities_at(pool, name, parameters, rows, kinds, values, misses, measurements, path, label):
    """Return S at a point. The file `path` keeps S for each label ("end", "start") with its values, thus a new run
    at the same point does not simulate again."""
    saved = dict(np.load(path)) if path.exists() else {}
    if f"{label}_values" in saved and np.array_equal(saved[f"{label}_values"], values):
        return saved[f"{label}_S"]
    ln_measured = np.log(measurements.delay_s.to_numpy())
    S = forward_sensitivities(pool, name, point_of(parameters, name, rows, values), rows, kinds,
                              misses + ln_measured, measurements)
    saved.update({f"{label}_values": values, f"{label}_S": S})
    np.savez(path, **saved)
    return S


def search(pool, name, parameters, measurements, rows, kinds, box_low, box_high, state_file):
    """Run the sequential mixed-integer linear programming of one mechanism. Return its values at the last point,
    the misses there, the last radius, the number of measurements that fit after each kept round, and the gap of
    the solver in each kept round."""
    u = measurements.uncertainty_2sigma.to_numpy()
    ln_measured = np.log(measurements.delay_s.to_numpy())
    if state_file.exists():
        state = np.load(state_file)
        values, radius = state["values"], float(state["radius"])
        history, gaps = list(state["history"]), list(state["gaps"])
        finished, use_step7 = bool(state["finished"]), False
        print(f"{name}: continue after round {len(history) - 1}: {history[-1]} measurements fit"
              f"{'; the search is finished' if finished else ''}", flush=True)
    else:
        values = parameters.loc[rows, name].to_numpy()
        radius, history, gaps, use_step7, finished = FIRST_RADIUS, [], [], True, False

    def misses_at(v):
        return ln_delays(pool, name, [point_of(parameters, name, rows, v)], measurements)[0] - ln_measured

    current = misses_at(values)
    count = int(fits(current, u).sum())
    if not history:
        history.append(count)
        gaps.append(float("nan"))
    print(f"{name}: start: {count} of {len(u)} measurements fit", flush=True)
    for round_number in range(len(history), 0 if finished else MOST_ROUNDS + 1):
        start = time.perf_counter()
        if use_step7:
            data = np.load(sens.OUT / f"{core.core_file(name).stem}.npz")
            position = {row: j for j, row in enumerate(data["parameter_rows"])}
            S = np.nan_to_num(data["central"][[position[row] for row in rows]].T)
            use_step7 = False
        else:
            S = forward_sensitivities(pool, name, point_of(parameters, name, rows, values), rows, kinds,
                                      current + ln_measured, measurements)
        while True:
            step, _, predicted, gap = largest_group(current, S, u, box_low - values, box_high - values, radius)
            trial = values + step
            trial_misses = misses_at(trial)
            trial_count = int(fits(trial_misses, u).sum())
            print(f"{name} round {round_number}: radius {radius:.3f}, predicted {predicted} (solver gap {gap:.1%}), "
                  f"direct {trial_count} measurements fit", flush=True)
            if trial_count > count:
                radius = min(LARGEST_RADIUS, 2 * radius) if trial_count >= predicted else radius
                break
            radius /= 2
            if radius < SMALLEST_RADIUS:
                break
        if trial_count <= count:
            print(f"{name}: no step fits more measurements; the search stops", flush=True)
            break
        values, current, count = trial, trial_misses, trial_count
        history.append(count)
        gaps.append(gap)
        np.savez(state_file, values=values, radius=radius, history=np.array(history), gaps=np.array(gaps),
                 finished=False)
        print(f"{name} round {round_number} kept: {count} measurements fit ({time.perf_counter() - start:.0f} s)",
              flush=True)
    np.savez(state_file, values=values, radius=radius, history=np.array(history), gaps=np.array(gaps), finished=True)
    return values, current, radius, history, gaps


def main(names, limit, out):
    out.mkdir(parents=True, exist_ok=True)
    parameters = pd.read_csv(space.OUT / "parameters.csv")
    measurements = pd.read_csv(core.MEASUREMENTS)
    u = measurements.uncertainty_2sigma.to_numpy()
    ln_measured = np.log(measurements.delay_s.to_numpy())
    table, regions = [], []
    group_table = measurements[["source", "temperature_K", "pressure_Pa", "uncertainty_2sigma"]].copy()
    with ProcessPoolExecutor(max_workers=fit_test.WORKERS) as pool:
        for name in names:
            stem = core.core_file(name).stem
            rows = active_rows(name, limit)
            kinds = parameters.kind[rows].to_numpy()
            box_low, box_high = parameters.allowed_low[rows].to_numpy(), parameters.allowed_high[rows].to_numpy()
            values, current, radius, history, gaps = search(pool, name, parameters, measurements, rows, kinds,
                                                            box_low, box_high, out / f"state_{stem}.npz")
            saved = out / f"sensitivities_{stem}.npz"
            S = sensitivities_at(pool, name, parameters, rows, kinds, values, current, measurements, saved, "end")
            group = fits(current, u)
            step, margin = middle_of_group(current[group], S[group], u[group],
                                           np.maximum(box_low - values, -radius), np.minimum(box_high - values, radius))
            middle = values + step
            middle_misses = ln_delays(pool, name, [point_of(parameters, name, rows, middle)], measurements)[0] - ln_measured
            kept = fits(middle_misses, u)
            if kept[group].all():
                print(f"{name}: the middle of the group (linear margin {margin:.2f} u) keeps every measurement of the "
                      f"group; {int(kept.sum())} measurements fit there", flush=True)
                values, current, group = middle, middle_misses, kept
            else:
                print(f"{name}: the middle of the group (linear margin {margin:.2f} u) loses "
                      f"{int((group & ~kept).sum())} measurements of the group; the start point stays at the last "
                      f"point of the search", flush=True)
            S = sensitivities_at(pool, name, parameters, rows, kinds, values, current, measurements, saved, "start")
            table.append(pd.DataFrame({"mechanism": name, "parameter_row": rows, "key": parameters.key[rows],
                                       "kind": kinds, "anchor_K": parameters.anchor_K[rows],
                                       "published": parameters.loc[rows, name], "start": values,
                                       "allowed_low": box_low, "allowed_high": box_high}))
            low, high, group_low, group_high = region(current[group], S[group], u[group], box_low - values,
                                                      box_high - values)
            Vt, singular, z_low, z_high = ridge_region(current[group], S[group], u[group], box_low - values,
                                                       box_high - values)
            np.savez(out / f"ridge_{stem}.npz", parameter_rows=rows, start=values, allowed_low=box_low,
                     allowed_high=box_high, Vt=Vt, singular=singular, z_low=z_low, z_high=z_high)
            regions.append(pd.DataFrame({"mechanism": name, "parameter_row": rows, "start": values,
                                         "region_low": values + low, "region_high": values + high,
                                         "group_low": values + group_low, "group_high": values + group_high}))
            group_table[f"in_group {name}"] = group
            group_table[f"miss {name}"] = current
            print(f"{name}: the group has {int(group.sum())} of {len(group)} measurements; measurements that fit by "
                  f"kept round {history}; solver gap by kept round {np.round(gaps, 3).tolist()}", flush=True)
    pd.concat(table).to_csv(out / "start_point.csv", index=False, float_format=FULL_PRECISION)
    pd.concat(regions).to_csv(out / "region.csv", index=False, float_format=FULL_PRECISION)
    group_table.to_csv(out / "group.csv", index_label="row", float_format=FULL_PRECISION)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("mechanisms", nargs="*", default=list(core.MECHANISMS))
    parser.add_argument("--active-limit", type=float, default=sens.ACTIVE_LIMIT)
    parser.add_argument("--out", type=lambda path: core.HERE / path, default=OUT)
    arguments = parser.parse_args()
    main(arguments.mechanisms, arguments.active_limit, arguments.out)
