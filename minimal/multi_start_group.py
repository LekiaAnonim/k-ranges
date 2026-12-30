"""The group search from many starts: does the largest group of one mechanism depend on the start of its search?

The group search (largest_group.py) starts at the base point of the mechanism. Each round keeps a step only when more
measurements fit, thus the search finds the largest group that it can reach from that start. A different start can
reach a larger group, or a group of the same size with different measurements, at a different place of the allowed
box. This module runs the same search from many starts and compares the groups that it finds with the group of
<out>/<mechanism>_group.npz. It has three parts:
  1. The starts. The published points of the other mechanisms on the active parameters of this mechanism (a parameter
     that a mechanism does not have keeps the value of this mechanism), and SAMPLES quasi-random points (scrambled
     Sobol) of the allowed box. A linear program moves each start to the nearest point (in units of the allowed width)
     that is in the box and satisfies the rows of the priors (global_start.nearest_allowed). Direct simulation of all
     measurements at each start gives the number of measurements that fit and their total excess,
     sum of max(|miss_i| - u_i, 0) / u_i.
  2. The searches. The search of largest_group.py, with the rows of the priors as hard constraints on each step
     (global_start.search_with_rows), runs from each published point of the other mechanisms and from the BEST
     quasi-random starts (most measurements fit, then the smallest total excess).
  3. The comparison. For the end of each search, the comparison gives the number of measurements that fit, the
     measurements that are in the group of the base point and not at the end, the measurements that fit at the end and
     are not in the group, and the distance from the start point of the group: the largest |p_j - start_j| / width_j.
The result answers two questions. First, an end with more measurements than the group shows that the group is not
the largest group. Second, an end with as many measurements as the group but other measurements shows a second
group, whose feasible set the walks do not visit. When every end has fewer measurements, or the same measurements,
the starts did not find a better group. This is a search with starts, not a proof: a group that no start reaches
stays unseen.

The allowed limits are those of the walks: the step-4 limits, or the widened limits of <out>/<mechanism>_allowed.csv
when this file exists (walk_to_corners.group_problem).

run (from k_ranges): python -m minimal.multi_start_group JOB_FILE [--samples N] [--best K]
    with the mechanism in run.selected_mechanisms (the first one).
The results are <out>/<mechanism>_multi_start_group.npz (every start, every end and every direct simulation) and
<out>/<mechanism>_multi_start_group.csv (one row for each search).
"""
import argparse
import time

import numpy as np
import pandas as pd
from scipy.stats import qmc

from minimal import fit_test
from minimal import global_start as gs
from minimal import job
from minimal import problem as pr
from minimal import walk_to_corners as wc

SEED = 11


def problem_with_all_measurements(name, out):
    """Return the problem of the mechanism with every measurement of its group file, the limits of the walks, the
    group of the base point (a boolean array over the measurements) and the start point of that group."""
    group_problem, start = wc.group_problem(name, out)
    saved = np.load(out / f"{group_problem.stem}_group.npz")
    everything = pr.problem_of(name, saved["parameter_rows"], saved["measurement_rows"])
    everything.low, everything.high, everything.width = group_problem.low, group_problem.high, group_problem.width
    return everything, group_problem.prior_rows, saved["group"].astype(bool), start


def starting_points(problem, samples, G, h):
    """Return the starts and their labels: the published points of the other mechanisms and the quasi-random points,
    each moved to the nearest point of the box that satisfies G p <= h. A start without such a point is left out."""
    table = problem.parameters.loc[problem.rows]
    raw, labels = [], []
    for other in job.JOB["mechanisms"]:
        if other != problem.name and other in table:
            raw.append(np.where(table[other].notna(), table[other], table[problem.name]).astype(float))
            labels.append(f"published {other}")
    sobol = qmc.Sobol(d=len(problem.rows), scramble=True, seed=SEED).random(samples)
    raw.extend(problem.low + sobol * problem.width)
    labels.extend(f"sample {i}" for i in range(samples))
    starts, kept = [], []
    for q, label in zip(raw, labels):
        p = gs.nearest_allowed(problem, q, G, h)
        if p is not None:
            starts.append(p)
            kept.append(label)
    return np.array(starts), kept


def comparison_row(label, problem, end, miss, history, group, group_start):
    """Return the comparison of the end of one search with the group of the base point (item 3 of the docstring)."""
    fit = pr.fits(miss, problem)
    return {"start": label, "fit": int(fit.sum()), "group_size": int(group.sum()),
            "group_fits_here": int((fit & group).sum()),
            "group_not_here": int((group & ~fit).sum()), "here_not_in_group": int((fit & ~group).sum()),
            "same_measurements": bool(np.array_equal(fit, group)),
            "distance_from_group_start": float(np.max(np.abs(end - group_start) / problem.width)),
            "rounds_kept": len(history) - 1, "fit_after_each_kept_round": " ".join(map(str, history))}


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("job_file")
    parser.add_argument("--samples", type=int, default=64, help="quasi-random starts (a power of 2)")
    parser.add_argument("--best", type=int, default=4, help="quasi-random starts that get a search")
    options = parser.parse_args()
    name = job.setting("run", "selected_mechanisms")[0]
    out = job.OUT

    def log(text):
        print(f"{name}: {text}", flush=True)

    problem, priors, group, group_start = problem_with_all_measurements(name, out)
    n = len(problem.rows)
    G, h = (priors.G, priors.h) if priors is not None else (np.zeros((0, n)), np.zeros(0))
    log(f"{n} active parameters, {len(problem.u)} measurements, {len(h)} rows of the priors; the group of the base "
        f"point has {int(group.sum())} measurements")

    began = time.perf_counter()
    starts, labels = starting_points(problem, options.samples, G, h)
    with fit_test.simulation_pool() as pool, pr.recording() as record:
        start_miss = pr.misses(pool, problem, starts)
        fit_count = np.sum(np.abs(start_miss) <= problem.u, axis=1)
        excess = gs.excess_of(start_miss, problem.u)
        order = [int(i) for i in np.lexsort((excess, -fit_count))]
        log(f"the starts: {len(starts)} points in {time.perf_counter() - began:.0f} s; measurements that fit: "
            f"median {int(np.median(fit_count))}, largest {int(fit_count.max())}")
        published = [i for i, label in enumerate(labels) if label.startswith("published")]
        sampled = [i for i in order if i not in published][:options.best]
        rows, ends, end_misses = [], [], []
        for i in published + sampled:
            log(f"search from {labels[i]}: {fit_count[i]} measurements fit, total excess {excess[i]:.1f}")
            end, miss, history = gs.search_with_rows(pool, problem, starts[i], G, h, lambda t: log(t))
            row = comparison_row(labels[i], problem, end, miss, history, group, group_start)
            row["priors_hold"] = bool(np.all(G @ end <= h + 1e-9))
            log(f"  end: {row['fit']} fit; {row['group_fits_here']} of the {row['group_size']} measurements of the "
                f"group fit here, {row['here_not_in_group']} other measurements fit here; distance from the start "
                f"point of the group {row['distance_from_group_start']:.3f} of the allowed width; "
                f"{time.perf_counter() - began:.0f} s")
            rows.append(row), ends.append(end), end_misses.append(miss)
        points, misses, calls = record.arrays(n, len(problem.u))

    table = pd.DataFrame(rows)
    larger = table[table.fit > group.sum()]
    other_same_size = table[(table.fit == group.sum()) & ~table.same_measurements]
    log(f"the largest group found from the starts has {table.fit.max()} measurements; the group of the base point has "
        f"{int(group.sum())}")
    log(f"searches that end with a larger group: {len(larger)}; with another group of the same size: "
        f"{len(other_same_size)}")
    stem = problem.stem
    table.to_csv(out / f"{stem}_multi_start_group.csv", index=False)
    np.savez(out / f"{stem}_multi_start_group.npz", starts=starts, start_labels=np.array(labels),
             start_miss=start_miss, start_fit_count=fit_count, ends=np.array(ends), end_miss=np.array(end_misses),
             group=group, group_start=group_start, measurement_rows=problem.measurements.index.to_numpy(),
             parameter_rows=problem.rows, allowed_low=problem.low, allowed_high=problem.high,
             points=points, misses=misses, call=calls)
    log(f"written {out / f'{stem}_multi_start_group.csv'} and .npz; {time.perf_counter() - began:.0f} s in all")


if __name__ == "__main__":
    main()
