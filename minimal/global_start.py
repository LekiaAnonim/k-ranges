"""A global search before the local walk: find points where a linear target holds (for example, an apparent activation
energy Ea >= a value) and as many measurements as possible fit, from many starts in the allowed box.

The local walks (walk_to_corners.py, direction_walk.py) start at known fitting points and follow the linear model.
They stop where the measurements on the edge hold them, and they cannot see a part of F far from their start.
Random points of the allowed box do not find F: gate test 4 (PLAN.md, 2026-12-13) found no fitting point in 960 040
simulations, because F fills about 2.4e-7 of the allowed volume. Thus this search starts from points that already
satisfy the target and the priors, and then it moves the fit there. It has three stages:
  1. The starts. The published points of every mechanism on the active parameters of this mechanism (a parameter that
     a mechanism does not have keeps the value of this mechanism), and SAMPLES quasi-random points (scrambled Sobol)
     of the allowed box. A linear program moves each start to the nearest point (in units of the allowed width) that
     is in the box, satisfies the rows of the priors (priors.py) and satisfies the target. Direct simulation of all
     measurements at each start gives the number of measurements of the group (step 8.1) that fit and their total
     excess, sum of max(|miss_i| - u_i, 0) / u_i.
  2. The fit search with the target. From the BEST starts (most measurements of the group fit, then the smallest
     total excess), the search of step 8.1 (largest_group.largest_group_step) runs with all measurements, and with the
     target and the rows of the priors as hard constraints on each step. These rows are exact, because ln k is linear
     in the parameters. The result is the largest set of measurements that fit at one point with the target.
  3. The local walk. When a point of stage 2 fits every measurement of the group, the direction walk
     (direction_walk.walk_along) starts there and makes the target function as large as possible, with the rows of the
     priors.
The search cannot prove that no point with the target fits the group: it is a search with starts, not a bound.

run (from k_ranges): python -m minimal.global_start JOB_FILE --key KEY --low-anchor T1 --high-anchor T2
                     [--target network | --target VALUE] [--samples N] [--best K] [--name NAME]
The target is Ea >= VALUE (kcal/mol) between the anchors. With --target network, VALUE is the lower end of the
interval of the network slope (priors.py, network slopes, with the sigmas of the priors file). The result is
<out>/<mechanism>_directions/<name>.npz.
"""
import os
import sys
from pathlib import Path

if __name__ == "__main__" and len(sys.argv) > 1:
    os.environ["K_RANGES_JOB"] = str(Path(sys.argv[1]).resolve())

import argparse
import time

import numpy as np
import yaml
from scipy.optimize import linprog
from scipy.stats import qmc

from minimal import direction_walk as dw
from minimal import fit_test
from minimal import job
from minimal import largest_group
from minimal import priors as prior_laws
from minimal import problem as pr
from minimal import walk_to_corners as wc

SEED = 7


def target_rows(direction, factor, target):
    """Return (G, h) of the row -factor x (direction @ p) <= -target, that is Ea >= target."""
    return -factor * direction[None, :], np.array([-target])


def network_target(problem, key, low_anchor, high_anchor):
    """Return the lower end of the 2 sigma interval of the network slope of the rate between the anchors (the sigmas
    of the priors file), in kcal/mol."""
    network, anchors = prior_laws.network_solution()
    given = yaml.safe_load(Path(prior_laws.PRIORS_FILE).read_text())
    sigmas = float(((given.get("laws") or {}).get("network_slopes") or {}).get("sigmas", 2.0))
    index = network.index(key, "ln k")
    a, b = (int(np.argmin(np.abs(anchors - t))) for t in (low_anchor, high_anchor))
    if index is None or not (network.covered[index[a]] and network.covered[index[b]]):
        raise SystemExit(f"the rate network does not cover {key} at both anchors")
    factor = prior_laws.GAS_CONSTANT_KCAL / (1 / anchors[a] - 1 / anchors[b])
    c = np.zeros(len(anchors))
    c[b], c[a] = 1.0, -1.0
    covariance = network.covariance[np.ix_(index, index)]
    return factor * (c @ network.value[index] - sigmas * np.sqrt(c @ covariance @ c))


def nearest_allowed(problem, q, G, h):
    """Return the point p nearest to q in the sum of |p_j - q_j| / width_j, with p in the allowed box and G p <= h, or
    None when no such point exists."""
    n = len(q)
    # the unknowns are (p, d) with d_j >= |p_j - q_j| / width_j
    scale = np.diag(1 / problem.width)
    A_ub = np.block([[scale, -np.eye(n)], [-scale, -np.eye(n)], [G, np.zeros((len(h), n))]])
    b_ub = np.concatenate([scale @ q, -scale @ q, h])
    bounds = list(zip(problem.low, problem.high)) + [(0, None)] * n
    result = linprog(np.r_[np.zeros(n), np.ones(n)], A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
    return result.x[:n] if result.success else None


def excess_of(miss, u):
    """Return the total excess sum of max(|miss_i| - u_i, 0) / u_i; a failed simulation (nan) counts as 10."""
    return np.where(np.isnan(miss), 10.0, np.maximum(np.abs(miss) - u, 0.0) / u).sum(axis=-1)


def search_with_rows(pool, problem, p, G, h, log):
    """The search of step 8.1 (largest_group.search) from the point p, with G p <= h as hard constraints on each step.
    Return the last point, the misses there and the number of measurements that fit after each kept round."""
    miss = pr.misses(pool, problem, p)[0]
    count, radius, S = int(pr.fits(miss, problem).sum()), largest_group.FIRST_RADIUS, None
    history = [count]
    while count < len(miss) and radius >= largest_group.SMALLEST_RADIUS:
        if S is None:
            S = pr.slopes(pool, problem, p, miss)
        b = np.maximum(h - G @ p, 0.0)
        step, predicted = largest_group.largest_group_step(miss, S, problem.u, np.maximum(problem.low - p, -radius),
                                                           np.minimum(problem.high - p, radius), G, b)
        trial_miss = pr.misses(pool, problem, p + step)[0]
        trial_count = int(pr.fits(trial_miss, problem).sum())
        kept = trial_count > count
        log(f"    radius {radius:.4f}: predicted {predicted}, direct {trial_count} ({'kept' if kept else 'not kept'})")
        if kept:
            p, miss, count, S = p + step, trial_miss, trial_count, None
            history.append(count)
        else:
            radius /= 2
    return p, miss, history


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("job_file")
    parser.add_argument("--key", required=True)
    parser.add_argument("--kind", default="ln k")
    parser.add_argument("--low-anchor", type=float, required=True)
    parser.add_argument("--high-anchor", type=float, required=True)
    parser.add_argument("--target", default="network", help="network, or Ea in kcal/mol")
    parser.add_argument("--samples", type=int, default=256, help="quasi-random starts (a power of 2)")
    parser.add_argument("--best", type=int, default=5, help="starts of stage 2")
    parser.add_argument("--name", default=None)
    options = parser.parse_args()
    name = job.setting("run", "selected_mechanisms")[0]
    out = job.OUT

    def log(text):
        print(f"{name}: {text}", flush=True)

    group_problem, _ = wc.group_problem(name, out)                 # the group of step 8.1, the limits of step 9.2
    saved = np.load(out / f"{group_problem.stem}_group.npz")
    everything = pr.problem_of(name, saved["parameter_rows"], saved["measurement_rows"])
    everything.low, everything.high, everything.width = group_problem.low, group_problem.high, group_problem.width
    in_group = np.isin(everything.measurements.index, group_problem.measurements.index)
    direction, factor = dw.activation_energy_direction(group_problem, options.key, options.kind, options.low_anchor,
                                                       options.high_anchor)
    target = (network_target(group_problem, options.key, options.low_anchor, options.high_anchor)
              if options.target == "network" else float(options.target))
    G_target, h_target = target_rows(direction, factor, target)
    priors = group_problem.prior_rows
    G_priors, h_priors = (priors.G, priors.h) if priors is not None else (np.zeros((0, len(direction))), np.zeros(0))
    G, h = np.vstack([G_priors, G_target]), np.concatenate([h_priors, h_target])
    log(f"target: Ea of {options.key} between {options.low_anchor:g} and {options.high_anchor:g} K >= {target:.3f} "
        f"kcal/mol; {len(h_priors)} rows of the priors; {len(everything.u)} measurements, {int(in_group.sum())} in "
        f"the group")

    # 1. the starts
    table = everything.parameters.loc[everything.rows]
    names = [m for m in job.JOB["mechanisms"]]
    published = [np.where(table[m].notna(), table[m], table[name]).astype(float) for m in names]
    sobol = qmc.Sobol(d=len(direction), scramble=True, seed=SEED).random(options.samples)
    sampled = everything.low + sobol * everything.width
    raw = np.vstack(published + [sampled])
    labels = [f"published {m}" for m in names] + [f"sample {i}" for i in range(options.samples)]
    starts, kept_labels = [], []
    for q, label in zip(raw, labels):
        p = nearest_allowed(everything, q, G, h)
        if p is not None:
            starts.append(p), kept_labels.append(label)
    if not starts:
        raise SystemExit("no point of the allowed box satisfies the priors and the target")
    starts = np.array(starts)
    began = time.perf_counter()
    with fit_test.simulation_pool() as pool:
        with pr.recording() as record:
            start_miss = pr.misses(pool, everything, starts)
            group_fit = np.sum(np.abs(start_miss[:, in_group]) <= everything.u[in_group], axis=1)
            all_fit = np.sum(np.abs(start_miss) <= everything.u, axis=1)
            excess = excess_of(start_miss[:, in_group], everything.u[in_group])
            order = np.lexsort((excess, -group_fit))
            log(f"stage 1: {len(starts)} starts in {time.perf_counter() - began:.0f} s; the best:")
            for i in order[:max(options.best, 8)]:
                log(f"  {kept_labels[i]}: Ea {factor * direction @ starts[i]:.2f}, group fit {group_fit[i]} of "
                    f"{int(in_group.sum())}, all fit {all_fit[i]} of {len(everything.u)}, group excess {excess[i]:.1f}")

            # 2. the fit search with the target
            results = []
            for i in order[:options.best]:
                log(f"stage 2 from {kept_labels[i]}")
                p, miss, history = search_with_rows(pool, everything, starts[i], G, h, log)
                fit = np.abs(miss) <= everything.u
                results.append((p, miss, history))
                log(f"  end: Ea {factor * direction @ p:.2f}, all fit {int(fit.sum())} of {len(fit)}, group fit "
                    f"{int(fit[in_group].sum())} of {int(in_group.sum())}; priors hold "
                    f"{bool(np.all(G_priors @ p <= h_priors + 1e-9))}; after each kept round {history}")
            group_fits = [bool(np.all(np.abs(m[in_group]) <= everything.u[in_group])) for _, m, _ in results]
            best = int(np.argmax([np.sum(np.abs(m[in_group]) <= everything.u[in_group]) for _, m, _ in results]))
            p_best, miss_best, _ = results[best]
            missing = everything.measurements[in_group & ~(np.abs(miss_best) <= everything.u)]
            log(f"the best end of stage 2 fits {int(np.sum(np.abs(miss_best[in_group]) <= everything.u[in_group]))} "
                f"of the {int(in_group.sum())} measurements of the group; the measurements of the group that do not fit "
                f"there:")
            for (row, m), value in zip(missing.iterrows(), miss_best[in_group & ~(np.abs(miss_best) <= everything.u)]):
                log(f"    row {row}: {m.file} #{m['index']}, {m.temperature_K:.0f} K, {m.pressure_Pa / 101325:.1f} atm, "
                    f"miss / u {value / everything.u[everything.measurements.index.get_loc(row)]:+.2f}")

        points, misses, calls = record.arrays(len(direction), len(everything.u))

        # 3. the local walk from a point that fits the group (its own record: it simulates only the group)
        end = None
        with pr.recording() as walk_record:
            if any(group_fits):
                first = group_fits.index(True)
                p0 = results[first][0]
                log(f"stage 3: the direction walk from the end of start {first + 1} of stage 2")
                end = dw.walk_along(pool, group_problem, p0, results[first][1][in_group], direction,
                                    lambda text: log(f"  {text}"))
                log(f"stage 3 end: Ea {factor * direction @ end[0]:.2f} after {end[2]} rounds; {end[4]}")
            else:
                log("stage 3: no end of stage 2 fits the whole group, thus no local walk")
        walk_points, walk_misses, _ = walk_record.arrays(len(direction), len(group_problem.u))
    folder = out / f"{group_problem.stem}_directions"
    folder.mkdir(exist_ok=True)
    stem = options.name or "".join(ch if ch.isalnum() else "_" for ch in options.key).strip("_") + "_global"
    np.savez(folder / f"{stem}.npz", direction=direction, factor=factor, target=target, starts=starts,
             start_labels=np.array(kept_labels), start_miss=start_miss, start_group_fit=group_fit,
             stage2_points=np.array([r[0] for r in results]), stage2_miss=np.array([r[1] for r in results]),
             stage2_group_fits=np.array(group_fits), walk_end=end[0] if end else np.full(len(direction), np.nan),
             in_group=in_group, measurement_rows=everything.measurements.index.to_numpy(),
             parameter_rows=everything.rows, allowed_low=everything.low, allowed_high=everything.high,
             points=points, misses=misses, call=calls, walk_points=walk_points, walk_misses=walk_misses)
    log(f"written {folder / f'{stem}.npz'}; {time.perf_counter() - began:.0f} s in all")


if __name__ == "__main__":
    main()
