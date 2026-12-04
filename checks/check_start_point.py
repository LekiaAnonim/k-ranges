"""This is the check of step 8a: the group of measurements that fit together, the start points and the region.

1. The code: on a small known problem (12 measurements, 2 parameters, a linear model), largest_group finds the same
   number of measurements as a search over all 4096 subsets of the measurements, each tested by a linear program.
2. A new direct simulation at each start point, in new processes, gives the misses of group.csv within SAME_LIMIT
   (the files describe the points that they name).
3. At each start point, every measurement of the group fits its published uncertainty, |miss_i| <= u_i, and every
   measurement that fits is in the group.
4. In each mechanism, each kept round fits more measurements, or the same number with a smaller total excess.
5. Each start point is inside the allowed box, and the ridge region contains the start point (z = 0 in each
   direction).
The check also reports, without a limit: the group by source and mechanism; the misses of the measurements outside
the group, in measurement uncertainties; the measurements that are in the group of every mechanism; the gap of the
solver in the last kept round; and the active parameters at an allowed end at the start point (they hold the result,
see "What holds each end" in PLAN.md).
Run start_point.py first. This check writes <out>/check_by_source.csv.
usage (from k_ranges): python -m checks.check_start_point [--out DIR]
       (default DIR: results/start_point; the test: results/start_point_test)
"""
import argparse
import itertools
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
from scipy.optimize import linprog

from minimal import core
from minimal import fit_test
from minimal import parameter_space as space
from standard import start_point

SAME_LIMIT = 1e-9
AT_END = 0.01                                 # within 1 % of the allowed width from an allowed end
TOLERANCE = 1e-12


def check_code():
    """Return the number of measurements of largest_group and of a search over all subsets on a known problem."""
    rng = np.random.default_rng(4)
    count, n = 12, 2
    S, miss, u = rng.normal(size=(count, n)), rng.normal(scale=1.5, size=count), np.full(count, 0.4)
    low, high = np.full(n, -1.0), np.full(n, 1.0)
    _, _, found, _ = start_point.largest_group(miss, S, u, low, high, radius=1.0)
    best = 0
    for size in range(count, 0, -1):
        for subset in itertools.combinations(range(count), size):
            k = list(subset)
            result = linprog(np.zeros(n), A_ub=np.vstack([S[k], -S[k]]),
                             b_ub=np.concatenate([u[k] - miss[k], u[k] + miss[k]]), bounds=list(zip(low, high)),
                             method="highs")
            if result.status == 0:
                best = size
                break
        if best:
            break
    return found, best


def main(out):
    found, best = check_code()
    print(f"1. the code: largest_group {found} measurements, search over all subsets {best} -> "
          f"{'pass' if found == best else 'FAIL'}")
    parameters = pd.read_csv(space.OUT / "parameters.csv")
    measurements = pd.read_csv(core.MEASUREMENTS)
    u = measurements.uncertainty_2sigma.to_numpy()
    ln_measured = np.log(measurements.delay_s.to_numpy())
    exact = dict(float_precision="round_trip")    # the default parser of pandas changes the last digits
    points = pd.read_csv(out / "start_point.csv", **exact)
    group_table = pd.read_csv(out / "group.csv", index_col="row", **exact)
    names = [name for name in core.MECHANISMS if f"in_group {name}" in group_table]

    with ProcessPoolExecutor(max_workers=fit_test.WORKERS) as pool:
        for name in names:
            own = points[points.mechanism == name]
            point = fit_test.point_of(parameters, name, own.parameter_row.to_numpy(), own.start.to_numpy())
            miss = fit_test.ln_delays(pool, name, [point], measurements)[0] - ln_measured
            saved = group_table[f"miss {name}"].to_numpy()
            same = float(np.nanmax(np.abs(miss - saved)))
            group = group_table[f"in_group {name}"].to_numpy()
            fit = fit_test.fits(saved, u)
            state = np.load(out / f"state_{core.core_file(name).stem}.npz")
            history, excesses = state["history"], state["excesses"]
            better = (np.diff(history) > 0) | ((np.diff(history) == 0) & (np.diff(excesses) < 0))
            print(f"{name}: 2. new simulation against the saved misses: largest difference {same:.1e} -> "
                  f"{'pass' if same <= SAME_LIMIT else 'FAIL'}; 3. the group has {int(group.sum())} measurements, "
                  f"of them {int((group & fit).sum())} fit; measurements that fit outside the group "
                  f"{int((fit & ~group).sum())} -> {'pass' if np.array_equal(group, fit) else 'FAIL'}; 4. measurements "
                  f"that fit by kept round {history.tolist()}, total excess {np.round(excesses, 1).tolist()} -> "
                  f"{'pass' if better.all() else 'FAIL'}; "
                  f"solver gap in the last kept round {state['gaps'][-1]:.1%}")
    inside = ((points.start >= points.allowed_low - TOLERANCE) & (points.start <= points.allowed_high + TOLERANCE)).all()
    contains = all(((r := np.load(out / f"ridge_{core.core_file(name).stem}.npz"))["z_low"] <= TOLERANCE).all()
                   and (r["z_high"] >= -TOLERANCE).all() for name in names)
    print(f"5. start points inside the allowed box -> {'pass' if inside else 'FAIL'}; each ridge region contains its "
          f"start point -> {'pass' if contains else 'FAIL'}")

    columns = {}
    for name in names:
        group = group_table[f"in_group {name}"]
        outside = (group_table[f"miss {name}"].abs() / group_table.uncertainty_2sigma)[~group]
        columns[(name, "in group")] = group.groupby(group_table.source).sum()
        columns[(name, "median miss outside (u)")] = outside.groupby(group_table.source[~group]).median()
        columns[(name, "largest miss outside (u)")] = outside.groupby(group_table.source[~group]).max()
    by_source = pd.DataFrame(columns)
    by_source.insert(0, ("", "measurements of the source"), group_table.source.value_counts())
    by_source = by_source.sort_values(("", "measurements of the source"), ascending=False)
    by_source.to_csv(out / "check_by_source.csv")
    in_every = np.logical_and.reduce([group_table[f"in_group {name}"].to_numpy() for name in names])
    print(f"\nreported, not a limit: the group by source (the misses are at the start point; u is the measurement "
          f"uncertainty). Measurements in the group of every mechanism: {int(in_every.sum())} of {len(in_every)}")
    print(by_source.round(2).to_string())
    width = points.allowed_high - points.allowed_low
    at_end = (np.minimum(points.start - points.allowed_low, points.allowed_high - points.start) <= AT_END * width)
    for name, part in points.assign(at_end=at_end, change=points.start - points.published).groupby("mechanism", sort=False):
        biggest = part.loc[part.change.abs().idxmax()]
        print(f"{name}: active parameters at an allowed end {int(part.at_end.sum())} of {len(part)}; largest change "
              f"from the published point {biggest.change:+.3f} ({biggest.key} {biggest.kind} {biggest.anchor_K:.0f} K)")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=lambda path: core.HERE / path, default=start_point.OUT)
    main(parser.parse_args().out)
