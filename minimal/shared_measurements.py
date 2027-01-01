"""The shared measurements of one mechanism: the measurements that fit at every point where a largest group fits.

The group search (largest_group.py) finds a largest group: a largest set of measurements that fit together at one
point. The group search from many starts (multi_start_group.py) shows that more than one group of this size can
exist, with different measurements. A range of k that one fixed set of measurements supports must therefore use the
measurements that every largest group contains: the shared measurements. With N the size of a largest group,

    measurement i is shared  if and only if  no point of the allowed box that satisfies the priors has N measurements
    that fit and measurement i among the measurements that do not fit.

This module tests each candidate measurement against this condition. It has four parts:
  1. The known points. These are points where at least as many measurements fit as in the group: the start point of
     the group, every simulated point of the search from many starts with that many, and the verified points of the
     walks. Direct simulation gives the misses of all measurements at each point that has no misses of all
     measurements yet. N is the largest number of measurements that fit at a known point. When N is larger than the
     size of the group, the group is not a largest group, and the larger groups replace it.
  2. The candidates. A candidate is a measurement that fits at every known point with N measurements that fit.
  3. The test at one known point. The search of largest_group.py runs from the point with one more row in each
     mixed-integer linear program: sum over the candidates of y_i <= (number of candidates) - 1. Thus a solution
     leaves at least one candidate out of the measurements that fit. The search keeps a step when at least one
     candidate does not fit at the new point and more measurements fit there than at the point before. The search
     stops with success when N measurements fit at a point where at least one candidate does not fit: each such
     candidate is not shared, and the point is a new known point. When more than N measurements fit at the new point,
     N becomes this number, and the candidates are made again by item 2. The search stops without success when the radius
     becomes smaller than SMALLEST_RADIUS, or when the linear model predicts fewer than N measurements: the
     prediction becomes smaller when the radius becomes smaller, thus a smaller radius cannot give N.
  4. The passes. A pass runs the test at each known point. At the start of each pass, the known points are put in
     order of the number of measurements that fit there, the largest number first, because a search from such a
     point needs fewer steps to reach N. After a success, the test runs again at the same point with the smaller set
     of candidates. The passes stop when a whole pass removes no candidate. The order changes only which test runs
     first; a complete pass tests every known point.
The candidates that remain are the shared measurements. This is a search, not a proof: a point that leaves a
candidate out and that no test reaches stays unseen, thus the set of shared measurements can be too large. It cannot
be too small, because each removal is a point of direct simulation where N measurements fit and the candidate does
not.

The allowed limits are those of the walks: the step-4 limits, or the widened limits of <out>/<mechanism>_allowed.csv
when this file exists (walk_to_corners.group_problem).

run (from k_ranges): python -m minimal.shared_measurements JOB_FILE
    with the mechanism in run.selected_mechanisms (the first one). Run multi_start_group.py first.
The results are <out>/<mechanism>_shared_measurements.csv (one row for each measurement) and
<out>/<mechanism>_shared_measurements.npz (the known points, their misses and every direct simulation).

The progress. After the known points are made and after each test, the module writes its state to
<out>/<mechanism>_shared_measurements_progress.npz: the known points and their misses, N, the candidates, the
removals, the pass and the next point to test, and the direct simulations until then. When the module starts and
this file exists, it continues from this state, thus a job that a time limit stopped does not begin again. The
module removes the file after it writes the results.
"""
import argparse
import os
import time

import numpy as np
import pandas as pd
from scipy.optimize import Bounds, LinearConstraint, milp

from minimal import fit_test
from minimal import job
from minimal import largest_group
from minimal import multi_start_group as msg
from minimal import problem as pr


def step_leaving_one_out(miss, S, u, step_low, step_high, G, b, candidates):
    """Return the step of the mixed-integer linear program of largest_group.largest_group_step with one more row,
    sum over the candidates of y_i <= (number of candidates) - 1, and the number of measurements that fit in the linear
    model. G s <= b are the rows of the priors on the step."""
    count, n = S.shape
    simulated = np.isfinite(miss) & np.all(np.isfinite(S), axis=1)
    miss, S = np.where(simulated, miss, 0.0), np.where(simulated[:, None], S, 0.0)
    reach = np.maximum(np.abs(step_low), np.abs(step_high))
    big = np.maximum(0.0, np.abs(miss) + np.abs(S) @ reach - u)
    constraints = [LinearConstraint(np.hstack([S, np.diag(big)]), -np.inf, u + big - miss),
                   LinearConstraint(np.hstack([-S, np.diag(big)]), -np.inf, u + big + miss),
                   LinearConstraint(np.r_[np.zeros(n), candidates.astype(float)][None, :], -np.inf,
                                    candidates.sum() - 1.0)]
    if len(b):
        constraints.append(LinearConstraint(np.hstack([G, np.zeros((len(b), count))]), -np.inf, b))
    result = milp(np.r_[np.zeros(n), -np.ones(count)], constraints=constraints,
                  integrality=np.r_[np.zeros(n), np.ones(count)],
                  bounds=Bounds(np.r_[step_low, np.zeros(count)], np.r_[step_high, simulated.astype(float)]),
                  options={"time_limit": largest_group.MILP_SECONDS})
    if result.x is None:
        return None, -1
    return result.x[:n], int(round(-result.fun))


def leave_out_search(pool, problem, p, miss, G, h, candidates, size, log):
    """Run the test of item 3 of the module docstring from the point p with the misses miss. Return the point and its
    misses when N = size measurements fit there and at least one candidate does not fit, or None."""
    def score(m):
        fit = pr.fits(m, problem)
        return int(fit.sum()) if np.any(candidates & ~fit) else -1

    current, radius, S = score(miss), largest_group.FIRST_RADIUS, None
    while current < size and radius >= largest_group.SMALLEST_RADIUS:
        if S is None:
            S = pr.slopes(pool, problem, p, miss)
        b = np.maximum(h - G @ p, 0.0)
        step, predicted = step_leaving_one_out(miss, S, problem.u, np.maximum(problem.low - p, -radius),
                                               np.minimum(problem.high - p, radius), G, b, candidates)
        if predicted < size:
            log(f"    radius {radius:.4f}: the linear model predicts {predicted} < {size}; no test value here")
            return None
        trial_miss = pr.misses(pool, problem, p + step)[0]
        trial = score(trial_miss)
        kept = trial > current
        log(f"    radius {radius:.4f}: predicted {predicted}, direct {int(pr.fits(trial_miss, problem).sum())} "
            f"with {int(np.sum(candidates & ~pr.fits(trial_miss, problem)))} candidates out "
            f"({'kept' if kept else 'not kept'})")
        if kept:
            p, miss, current, S = p + step, trial_miss, trial, None
        else:
            radius /= 2
    return (p, miss) if current >= size else None


def write_progress(path, state):
    """Write the dictionary state of arrays to path. The module writes a temporary file first and then replaces path
    with it, thus a job that stops during the write keeps the earlier progress file."""
    temporary = path.with_name(path.name + ".part")
    with open(temporary, "wb") as handle:
        np.savez(handle, **state)
    os.replace(temporary, path)


def read_progress(path, problem, group):
    """Return the state in the progress file path as a dictionary, or None when the file does not exist. The file
    must belong to the same active parameters, measurements and group as this run."""
    if not path.exists():
        return None
    saved = np.load(path, allow_pickle=False)
    same = (np.array_equal(saved["parameter_rows"], problem.rows)
            and np.array_equal(saved["measurement_rows"], problem.measurements.index.to_numpy())
            and np.array_equal(saved["group"], group))
    if not same:
        raise RuntimeError(f"{path} belongs to other active parameters, measurements or another group; remove the "
                           f"file to begin again")
    return {key: saved[key] for key in saved.files}


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("job_file")
    options = parser.parse_args()
    name = job.setting("run", "selected_mechanisms")[0]
    out = job.OUT

    def log(text):
        print(f"{name}: {text}", flush=True)

    problem, priors, group, group_start = msg.problem_with_all_measurements(name, out)
    n, size = len(problem.rows), int(group.sum())
    G, h = (priors.G, priors.h) if priors is not None else (np.zeros((0, n)), np.zeros(0))
    stem = problem.stem
    saved_group = np.load(out / f"{stem}_group.npz")
    many = np.load(out / f"{stem}_multi_start_group.npz", allow_pickle=True)
    verified = np.load(out / f"{stem}_verified_points.npz")
    began = time.perf_counter()

    progress_file = out / f"{stem}_shared_measurements_progress.npz"
    progress = read_progress(progress_file, problem, group)

    with fit_test.simulation_pool() as pool, pr.recording() as record:
        def candidates_of(size):
            # item 2: the measurements that fit at every known point with size measurements that fit
            chosen = np.ones(len(problem.u), dtype=bool)
            for f in fits:
                if f.sum() == size:
                    chosen &= f
            return chosen

        def all_simulations():
            # the direct simulations of the earlier jobs and of this job, with call numbers that do not repeat
            record_points, record_misses, calls = record.arrays(n, len(problem.u))
            first_call = earlier_calls.max() + 1 if len(earlier_calls) else 0
            return (np.vstack([earlier_points, record_points]), np.vstack([earlier_misses, record_misses]),
                    np.concatenate([earlier_calls, calls + first_call]))

        def save(pass_number, k, before):
            record_points, record_misses, calls = all_simulations()
            removed = sorted(removed_at)
            write_progress(progress_file, dict(
                points=np.array(points), misses=np.array(misses), labels=np.array(labels), size=size,
                candidates=candidates, removed_rows=np.array(removed, dtype=int),
                removed_labels=np.array([removed_at[i] for i in removed], dtype=str), pass_number=pass_number,
                next_point=k, before=before, group=group, parameter_rows=problem.rows,
                measurement_rows=problem.measurements.index.to_numpy(), record_points=record_points,
                record_misses=record_misses, call=calls))

        if progress is None:
            earlier_points, earlier_misses = np.empty((0, n)), np.empty((0, len(problem.u)))
            earlier_calls = np.empty(0, dtype=int)
            # 1. the known points
            points, misses, labels = [group_start], [saved_group["miss"]], ["start point of the group"]
            many_fit = np.sum(np.abs(many["misses"]) <= problem.u, axis=1)
            for k in np.flatnonzero(many_fit >= size):
                points.append(many["points"][k]), misses.append(many["misses"][k])
                labels.append(f"search from many starts, simulation {k}")
            corners = verified["point"][verified["counts"].astype(bool)]
            if len(corners):
                corner_miss = pr.misses(pool, problem, corners)
                points.extend(corners), misses.extend(corner_miss)
                labels.extend(f"verified point {k}" for k in range(len(corners)))
            fits = [pr.fits(m, problem) for m in misses]
            counts = np.array([f.sum() for f in fits])
            log(f"{n} active parameters, {len(problem.u)} measurements, {len(h)} rows of the priors; the group has "
                f"{size} measurements; {len(points)} known points ({len(corners)} verified points simulated in "
                f"{time.perf_counter() - began:.0f} s); measurements that fit there: {counts.min()} to {counts.max()}")
            removed_at = {}

            if counts.max() > size:
                log(f"{counts.max()} measurements fit at {int(np.sum(counts == counts.max()))} known points, more "
                    f"than the {size} of the group: the group is not a largest group, and N becomes {counts.max()}")
                size = int(counts.max())

            # 2. the candidates
            candidates = candidates_of(size)
            for i in np.flatnonzero(group & ~candidates):
                removed_at[i] = f"not in every known group of {size}"
            log(f"candidates: {int(candidates.sum())} measurements fit at every known point with {size} "
                f"measurements that fit")
            pass_number, k, before = 1, 0, int(candidates.sum())
        else:
            earlier_points, earlier_misses = progress["record_points"], progress["record_misses"]
            earlier_calls = progress["call"]
            points, misses = list(progress["points"]), list(progress["misses"])
            labels = [str(label) for label in progress["labels"]]
            fits = [pr.fits(m, problem) for m in misses]
            size, candidates = int(progress["size"]), progress["candidates"].astype(bool)
            removed_at = dict(zip(progress["removed_rows"].tolist(), progress["removed_labels"].tolist()))
            pass_number, k, before = (int(progress[key]) for key in ("pass_number", "next_point", "before"))
            log(f"continues from {progress_file}: pass {pass_number}, known point {k + 1} of {len(points)}, "
                f"N = {size}, {int(candidates.sum())} candidates")

        # 3 and 4. the tests and the passes
        while True:
            if k == 0:
                # the start of a pass: the known points with the most measurements that fit come first
                order = np.argsort([-int(f.sum()) for f in fits], kind="stable")
                points, misses = [points[j] for j in order], [misses[j] for j in order]
                labels, fits = [labels[j] for j in order], [fits[j] for j in order]
                before = int(candidates.sum())
                save(pass_number, k, before)
            while k < len(points):
                log(f"pass {pass_number}, {labels[k]} ({int(fits[k].sum())} fit): {int(candidates.sum())} "
                    f"candidates")
                found = leave_out_search(pool, problem, points[k], misses[k], G, h, candidates, size, log)
                if found is None:
                    k += 1
                    save(pass_number, k, before)
                    continue
                p, m = found
                fit = pr.fits(m, problem)
                label = f"new point {len(points)} (from {labels[k]})"
                points.append(p), misses.append(m), labels.append(label), fits.append(fit)
                if fit.sum() > size:
                    size = int(fit.sum())
                    log(f"  {label}: {size} measurements fit, more than N: N becomes {size}")
                    out_now = candidates & ~candidates_of(size)
                    candidates = candidates_of(size)
                    for i in np.flatnonzero(candidates):
                        removed_at.pop(i, None)       # a removal for a smaller N does not count for this N
                else:
                    out_now = candidates & ~fit
                    candidates &= fit
                for i in np.flatnonzero(out_now):
                    removed_at[i] = label
                log(f"  {label}: {int(fit.sum())} fit; {int(out_now.sum())} candidates do not fit there, "
                    f"{int(candidates.sum())} candidates remain; {time.perf_counter() - began:.0f} s")
                save(pass_number, k, before)
            log(f"pass {pass_number} ends: {before - int(candidates.sum())} candidates removed, "
                f"{int(candidates.sum())} remain; {time.perf_counter() - began:.0f} s")
            if int(candidates.sum()) == before:
                break
            pass_number, k = pass_number + 1, 0
        record_points, record_misses, calls = all_simulations()

    table = problem.measurements.copy()
    table["in_group"] = group
    table["in_largest_known_group"] = candidates_of(size)
    table["shared"] = candidates
    table["removed_at"] = [removed_at.get(i, "") for i in range(len(group))]
    table["fit_at_every_known_point"] = np.all(np.array([pr.fits(m, problem) for m in misses]), axis=0)
    table.to_csv(out / f"{stem}_shared_measurements.csv")
    np.savez(out / f"{stem}_shared_measurements.npz", points=np.array(points), misses=np.array(misses),
             labels=np.array(labels), shared=candidates, group=group, largest_size=size,
             measurement_rows=problem.measurements.index.to_numpy(), parameter_rows=problem.rows,
             record_points=record_points, record_misses=record_misses, call=calls)
    progress_file.unlink()
    log(f"the shared measurements: {int(candidates.sum())}; N = {size} (the group had {int(group.sum())}); written "
        f"{out / f'{stem}_shared_measurements.csv'} and .npz; {time.perf_counter() - began:.0f} s in all")


if __name__ == "__main__":
    main()
