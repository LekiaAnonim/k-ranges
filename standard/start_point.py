"""Step 8a finds, for each mechanism, the largest group of measurements that fit together at their published
uncertainties, and a start point where every measurement of the group fits. Step 8c (common_group.py) runs the same
search on all mechanisms together.

A measurement i fits in mechanism m when |miss_m,i| <= u_i, with miss_m,i = ln tau_sim,m,i - ln tau_meas,i at the
point of mechanism m and u_i its measurement uncertainty (2 sigma). No point of the allowed box fits all measurements
in any mechanism. This step changes no measurement and no uncertainty: it finds a point where the most measurements
fit, and those measurements are the group. The search takes a list of mechanisms, each with its own point. A
measurement counts when it fits in every mechanism of the list. Step 8a gives the list one mechanism; step 8c gives it
all mechanisms, and its group is the shared group.

The method is sequential mixed-integer linear programming. Each round:
  1. The misses come from direct simulation at the current point of each mechanism. S comes from forward differences
     at the current point (sensitivities.forward_sensitivities); the first round can use S that the caller gives
     (step 8a: step 7, central differences at the published point).
  2. One mixed-integer linear program (largest_group_in_every) finds a step of each mechanism inside a trust square of
     half-width `radius` and inside the allowed box, a flag y_i (0 or 1) for each measurement and an excess
     e_m,i >= 0 for each measurement and mechanism, with
       |miss_m,i + S_m,i . step_m| <= u_i (1 + e_m,i),   u_i e_m,i <= big_m,i (1 - y_i),
     big_m,i the largest |miss_m,i + S_m,i . step_m| in the square. y_i = 1 forces every e_m,i = 0: the measurement
     must fit in every mechanism. The program maximises sum y_i - weight * sum e_m,i. The weight makes
     weight * sum e < 1, thus the count comes first and the excess only chooses among the steps with the same count.
     Near an explosion limit a step that promises one more measurement often misses it in direct simulation; the
     excess term lets the walk keep a step that brings the other measurements closer. Each program has a time limit
     (MILP_SECONDS for one mechanism); the log gives the gap of the solver.
  3. Direct simulation at the new points. The step is kept when more measurements fit in every mechanism, or the
     same number with a smaller total excess, the sum over the mechanisms of sum max(0, |miss_m,i| / u_i - 1). A kept
     step that fits at least the predicted number doubles the radius; a step that is not kept halves it and the
     program runs again.
The walk stops when every measurement fits, when no step with a radius of SMALLEST_RADIUS or more is kept, when a kept
step with the same count lowers the total excess by less than STOP_CHANGE (relative), or after MOST_ROUNDS rounds.

Then the point of each mechanism moves to the middle of the group (moved_to_middle): the step inside the last trust
square that maximises the smallest margin t with |miss_i + S_i . step| <= u_i (1 - t) for each measurement of the
group. The middle replaces the last point only when direct simulation shows that every measurement of the group still
fits in this mechanism. The group is then the set of measurements that fit at the start point. Thus the move can add
measurements that are just outside their uncertainty at the last point of the walk. In the laptop test (2026-12-03), a
run without the move gave groups of 412 (Burke H2), 418 (Glarborg 2018) and 420 (GRI-Mech 3.0) measurements; with the
move, the groups are 413, 420 and 420. The three added measurements were 1.000 to 1.002 u from their measured values at
the last point of the walk, and 0.924 to 0.987 u at the middle.

Run sensitivities.py first. This step writes, in <out>:
  state_<mechanism>.npz after each round (a stopped run continues from it; a finished walk is not done again);
  sensitivities_<mechanism>.npz: S at the last point of the walk and at the start point;
  start_point.csv: the start point of each mechanism;
  group.csv: for each measurement and mechanism, in the group or not, and the miss at the start point;
  ridge_<mechanism>.npz: the region of step 8b about the start point (region.ridge_region).
usage (from k_ranges): python -m standard.start_point [MECHANISM ...] [--active-limit L] [--out DIR]
       defaults: every mechanism, sensitivities.ACTIVE_LIMIT, results/start_point
       test:     python -m standard.start_point --active-limit 5 --out results/start_point_test
"""
import argparse
import time
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from scipy.sparse import csr_matrix, diags, hstack

from minimal import core
from minimal import fit_test
from minimal import parameter_space as space
from standard import region
from minimal import sensitivities as sens
from minimal.fit_test import excess, fits, point_of

OUT = core.RESULTS / "start_point"
FIRST_RADIUS = 0.3
LARGEST_RADIUS = 1.0
SMALLEST_RADIUS = 0.01
MOST_ROUNDS = 30
STOP_CHANGE = 0.01                       # a kept step with the same count must lower the total excess by 1 % or more
MILP_SECONDS = 300


@dataclass
class Mechanism:
    """One mechanism of a search: its active parameters (rows of the parameters table), their kinds, their allowed
    box and the values where the search starts."""
    name: str
    rows: np.ndarray
    kinds: np.ndarray
    low: np.ndarray
    high: np.ndarray
    start: np.ndarray

    @property
    def stem(self):
        return core.core_file(self.name).stem


def fits_in_every(misses, u):
    """Return a flag for each measurement: True when it fits in every mechanism (misses: one array per mechanism)."""
    return np.logical_and.reduce([fits(miss, u) for miss in misses])


def total_excess(misses, u):
    """Return the total excess of all mechanisms: the sum over the mechanisms of fit_test.excess."""
    return sum(excess(miss, u) for miss in misses)


def largest_group_in_every(misses, slopes, u, lows, highs, radius, seconds=MILP_SECONDS):
    """Solve the mixed-integer linear program of one round (module docstring, item 2). misses, slopes (S), lows and
    highs have one entry for each mechanism; lows and highs are the allowed box about the current point. A measurement
    without a simulation (nan) in a mechanism cannot be in the group. Return the step of each mechanism, the flags of
    the predicted group, the predicted number and the relative gap of the solver.
    The variables of the program are x = [step of each mechanism, y, e of each mechanism]. milp minimises, thus the
    objective is -(sum y - weight * sum e). The integrality vector marks y as whole numbers, thus HiGHS solves the
    program by branch and bound."""
    count, mechanisms = len(u), len(slopes)
    sizes = [S.shape[1] for S in slopes]
    offset, n = np.r_[0, np.cumsum(sizes)], sum(sizes)
    simulated = np.logical_and.reduce([np.isfinite(miss) for miss in misses])
    constraints, step_low, step_high, weight_sum = [], [], [], 0.0
    for m, (miss, S, low, high) in enumerate(zip(misses, slopes, lows, highs)):
        miss = np.where(np.isfinite(miss), miss, 0.0)
        s_low, s_high = np.maximum(low, -radius), np.minimum(high, radius)
        step_low.append(s_low)
        step_high.append(s_high)
        big = np.abs(miss) + np.abs(S) @ np.maximum(np.abs(s_low), np.abs(s_high))
        weight_sum += np.sum(big / u)
        step_block = [csr_matrix((count, offset[m])), csr_matrix(S), csr_matrix((count, n - offset[m + 1]))]
        excess_block = [csr_matrix((count, m * count)), diags(u), csr_matrix((count, (mechanisms - m - 1) * count))]
        zeros = csr_matrix((count, count))
        minus_step, minus_excess = [-b for b in step_block], [-b for b in excess_block]
        constraints += [LinearConstraint(hstack([*step_block, zeros, *minus_excess]).tocsr(), -np.inf, u - miss),
                        LinearConstraint(hstack([*minus_step, zeros, *minus_excess]).tocsr(), -np.inf, u + miss),
                        LinearConstraint(hstack([csr_matrix((count, n)), diags(big), *excess_block]).tocsr(), -np.inf,
                                         big)]
    weight = 1.0 / (1.0 + weight_sum)                  # weight * sum e < 1, so the count always comes first
    result = milp(np.r_[np.zeros(n), -np.ones(count), weight * np.ones(mechanisms * count)], constraints=constraints,
                  integrality=np.r_[np.zeros(n), np.ones(count), np.zeros(mechanisms * count)],
                  bounds=Bounds(np.r_[np.concatenate(step_low), np.zeros((1 + mechanisms) * count)],
                                np.r_[np.concatenate(step_high), simulated.astype(float),
                                      np.full(mechanisms * count, np.inf)]),
                  options={"time_limit": seconds})
    if result.x is None:
        raise RuntimeError(result.message)
    group = result.x[n:n + count] > 0.5
    gap = float(result.mip_gap) if getattr(result, "mip_gap", None) is not None else float("nan")
    return [result.x[offset[m]:offset[m + 1]] for m in range(mechanisms)], group, int(group.sum()), gap


def largest_group(miss, S, u, low, high, radius):
    """Return largest_group_in_every for one mechanism: its step, the flags of the predicted group, the predicted
    number and the relative gap of the solver."""
    steps, group, count, gap = largest_group_in_every([miss], [S], u, [low], [high], radius)
    return steps[0], group, count, gap


def middle_of_group(miss, S, u, low, high):
    """Return the step that maximises the smallest margin t with |miss_i + S_i . step| <= u_i (1 - t) for each row,
    the step inside [low, high], and t. linprog minimises, thus the objective is -t. Call it with the rows of the
    group only."""
    n = S.shape[1]
    a_ub = np.vstack([np.hstack([S, u[:, None]]), np.hstack([-S, u[:, None]])])
    b_ub = np.concatenate([u - miss, u + miss])
    result = linprog(np.r_[np.zeros(n), -1.0], A_ub=a_ub, b_ub=b_ub, bounds=list(zip(low, high)) + [(None, 1.0)],
                     method="highs")
    if not result.success:
        raise RuntimeError(result.message)
    return result.x[:n], float(result.x[n])


def sensitivities_at(pool, name, parameters, rows, kinds, values, misses, measurements, path, label):
    """Return S at a point. The file `path` keeps S for each label ("end", "start") with its values, thus a new run
    at the same point does not simulate again."""
    saved = dict(np.load(path)) if path.exists() else {}
    if f"{label}_values" in saved and np.array_equal(saved[f"{label}_values"], values):
        return saved[f"{label}_S"]
    ln_measured = np.log(measurements.delay_s.to_numpy())
    S = sens.forward_sensitivities(pool, name, point_of(parameters, name, rows, values), rows, kinds,
                                   misses + ln_measured, measurements)
    saved.update({f"{label}_values": values, f"{label}_S": S})
    np.savez(path, **saved)
    return S


def search(pool, mechanisms, parameters, measurements, state_file, first_slopes, label, seconds=MILP_SECONDS):
    """Run the walk (steps 1 to 3 of the module docstring, round after round) on a list of mechanisms. first_slopes
    gives S of each mechanism for the first round of a new walk (None: forward differences). label starts each line of
    the log. Return the values of each mechanism at the last point, the misses there, the last radius, and for each
    kept round the number of measurements that fit in every mechanism and the gap of the solver."""
    u = measurements.uncertainty_2sigma.to_numpy()
    ln_measured = np.log(measurements.delay_s.to_numpy())
    where = "" if len(mechanisms) == 1 else " in every mechanism"
    if state_file.exists():
        state = np.load(state_file)
        values = [state[f"values {m.name}"] if f"values {m.name}" in state else state["values"] for m in mechanisms]
        radius = float(state["radius"])
        history, excesses, gaps = list(state["history"]), list(state["excesses"]), list(state["gaps"])
        finished, first_slopes = bool(state["finished"]), [None] * len(mechanisms)
        print(f"{label}: continue after round {len(history) - 1}: {history[-1]} measurements fit{where}"
              f"{'; the search is finished' if finished else ''}", flush=True)
    else:
        values = [m.start.copy() for m in mechanisms]
        radius, history, excesses, gaps, finished = FIRST_RADIUS, [], [], [], False

    def misses_at(all_values):
        return [fit_test.ln_delays(pool, m.name, [point_of(parameters, m.name, m.rows, v)], measurements)[0]
                - ln_measured for m, v in zip(mechanisms, all_values)]

    def save(done):
        np.savez(state_file, radius=radius, history=np.array(history), excesses=np.array(excesses),
                 gaps=np.array(gaps), finished=done, **{f"values {m.name}": v for m, v in zip(mechanisms, values)})

    current = misses_at(values)
    count, total = int(fits_in_every(current, u).sum()), total_excess(current, u)
    if not history:
        history.append(count)
        excesses.append(total)
        gaps.append(float("nan"))
    print(f"{label}: start: {count} of {len(u)} measurements fit{where}; total excess {total:.1f}", flush=True)
    stopped = finished
    for round_number in range(len(history), MOST_ROUNDS + 1):
        if not stopped and count == len(u):
            print(f"{label}: every measurement fits{where}; the total excess is 0, thus no step can fit more or lower "
                  "it; the search stops", flush=True)
            stopped = True
        if stopped:
            break
        start = time.perf_counter()
        # 1. the sensitivities at the current points
        slopes = [S if S is not None else sens.forward_sensitivities(
                      pool, m.name, point_of(parameters, m.name, m.rows, v), m.rows, m.kinds, miss + ln_measured,
                      measurements)
                  for m, v, miss, S in zip(mechanisms, values, current, first_slopes)]
        first_slopes = [None] * len(mechanisms)
        # 2 and 3. the program and the direct check, with a smaller radius until a step is kept
        kept = False
        while radius >= SMALLEST_RADIUS:
            steps, _, predicted, gap = largest_group_in_every(current, slopes, u,
                                                              [m.low - v for m, v in zip(mechanisms, values)],
                                                              [m.high - v for m, v in zip(mechanisms, values)],
                                                              radius, seconds)
            trial = [v + s for v, s in zip(values, steps)]
            trial_misses = misses_at(trial)
            trial_count, trial_total = int(fits_in_every(trial_misses, u).sum()), total_excess(trial_misses, u)
            kept = trial_count > count or (trial_count == count and trial_total < total)
            print(f"{label} round {round_number}: radius {radius:.3f}, predicted {predicted} (solver gap {gap:.1%}), "
                  f"direct {trial_count} measurements fit{where}, total excess {trial_total:.1f} "
                  f"({'kept' if kept else 'not kept'})", flush=True)
            if kept:
                radius = min(LARGEST_RADIUS, 2 * radius) if trial_count >= predicted else radius
                break
            radius /= 2
        if not kept:
            print(f"{label}: no step fits more measurements{where} or brings them closer; the search stops", flush=True)
            stopped = True
            break
        small = trial_count == count and (total - trial_total) < STOP_CHANGE * total
        values, current, count, total = trial, trial_misses, trial_count, trial_total
        history.append(count)
        excesses.append(total)
        gaps.append(gap)
        save(False)
        print(f"{label} round {round_number} kept: {count} measurements fit{where}, total excess {total:.1f} "
              f"({time.perf_counter() - start:.0f} s)", flush=True)
        if small:
            print(f"{label}: the last step changed the total excess by less than {STOP_CHANGE:.0%}; the search stops",
                  flush=True)
            stopped = True
    if not stopped:
        print(f"{label}: the search reached {MOST_ROUNDS} rounds; a new run continues it", flush=True)
    save(stopped)
    return values, current, radius, history, gaps


def moved_to_middle(pool, parameters, measurements, m, value, miss, S, group, radius):
    """Return the values and the misses of mechanism m at the middle of the group (module docstring) when direct
    simulation there keeps every measurement of the group, else at its last point. Measurements outside the group can
    fit at the middle, thus the caller finds the group again from the returned misses."""
    u = measurements.uncertainty_2sigma.to_numpy()
    step, margin = middle_of_group(miss[group], S[group], u[group], np.maximum(m.low - value, -radius),
                                   np.minimum(m.high - value, radius))
    middle = value + step
    middle_misses = fit_test.ln_delays(pool, m.name, [point_of(parameters, m.name, m.rows, middle)],
                                       measurements)[0] - np.log(measurements.delay_s.to_numpy())
    kept = fits(middle_misses, u)
    if kept[group].all():
        print(f"{m.name}: the middle of the group (linear margin {margin:.2f} u) keeps every measurement of the "
              f"group; {int(kept.sum())} measurements fit there", flush=True)
        return middle, middle_misses
    print(f"{m.name}: the middle of the group (linear margin {margin:.2f} u) loses {int((group & ~kept).sum())} "
          f"measurements of the group; the start point stays at the last point of the search", flush=True)
    return value, miss


def main(names, limit, out):
    out.mkdir(parents=True, exist_ok=True)
    parameters = pd.read_csv(space.OUT / "parameters.csv")
    measurements = pd.read_csv(core.MEASUREMENTS)
    u = measurements.uncertainty_2sigma.to_numpy()
    table = []
    group_table = measurements[["source", "temperature_K", "pressure_Pa", "uncertainty_2sigma"]].copy()
    with ProcessPoolExecutor(max_workers=fit_test.WORKERS) as pool:
        for name in names:
            rows = sens.active_rows(name, limit)
            m = Mechanism(name, rows, parameters.kind[rows].to_numpy(), parameters.allowed_low[rows].to_numpy(),
                          parameters.allowed_high[rows].to_numpy(), parameters.loc[rows, name].to_numpy())
            step7 = np.load(sens.OUT / f"{m.stem}.npz")                 # S of step 7 for the first round
            position = {row: j for j, row in enumerate(step7["parameter_rows"])}
            S7 = np.nan_to_num(step7["central"][[position[row] for row in rows]].T)
            [values], [current], radius, history, gaps = search(pool, [m], parameters, measurements,
                                                                out / f"state_{m.stem}.npz", [S7], name)
            saved = out / f"sensitivities_{m.stem}.npz"
            S = sensitivities_at(pool, name, parameters, rows, m.kinds, values, current, measurements, saved, "end")
            values, current = moved_to_middle(pool, parameters, measurements, m, values, current, S,
                                              fits(current, u), radius)
            group = fits(current, u)
            # the files of the start point
            S = sensitivities_at(pool, name, parameters, rows, m.kinds, values, current, measurements, saved, "start")
            table.append(pd.DataFrame({"mechanism": name, "parameter_row": rows, "key": parameters.key[rows],
                                       "kind": m.kinds, "anchor_K": parameters.anchor_K[rows],
                                       "published": parameters.loc[rows, name], "start": values,
                                       "allowed_low": m.low, "allowed_high": m.high}))
            Vt, singular, z_low, z_high = region.ridge_region(current[group], S[group], u[group], m.low - values,
                                                              m.high - values)
            np.savez(out / f"ridge_{m.stem}.npz", parameter_rows=rows, start=values, allowed_low=m.low,
                     allowed_high=m.high, Vt=Vt, singular=singular, z_low=z_low, z_high=z_high)
            group_table[f"in_group {name}"] = group
            group_table[f"miss {name}"] = current
            print(f"{name}: the group has {int(group.sum())} of {len(group)} measurements; measurements that fit by "
                  f"kept round {history}; solver gap by kept round {np.round(gaps, 3).tolist()}", flush=True)
    pd.concat(table).to_csv(out / "start_point.csv", index=False, float_format=core.FULL_PRECISION)
    group_table.to_csv(out / "group.csv", index_label="row", float_format=core.FULL_PRECISION)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("mechanisms", nargs="*", default=list(core.MECHANISMS))
    parser.add_argument("--active-limit", type=float, default=sens.ACTIVE_LIMIT)
    parser.add_argument("--out", type=lambda path: core.HERE / path, default=OUT)
    arguments = parser.parse_args()
    main(arguments.mechanisms, arguments.active_limit, arguments.out)
