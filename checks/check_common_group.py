"""This is the check of step 8c: the shared group, the start points of each mechanism for it, and the regions.

1. The code: on a small known problem (2 mechanisms with 2 parameters each, 10 measurements, a linear model),
   start_point.largest_group_in_every finds the same number of measurements as a search over all 1024 subsets of
   the measurements.
   A subset passes when a linear program finds a point in each mechanism where every measurement of the subset fits.
   The measurements that the program flags pass this test too. Reported: the group of each mechanism alone, which
   is larger than the shared group in this problem.
2. A new direct simulation at each start point, in new processes, gives the misses of group.csv within SAME_LIMIT.
3. At the start points, every measurement of the shared group fits in every mechanism, and every measurement that
   fits in every mechanism is in the shared group.
4. Each kept round fits more measurements in every mechanism, or the same number with a smaller total excess.
5. The shared group has at least as many measurements as the set of measurements in all the groups of step 8a.
6. Each start point is inside the allowed box, and each region contains both start points of its mechanism (the
   start point of the shared group at z = 0 and the start point of step 8a).
The check also reports, without a limit: the shared group and the groups of step 8a by source; the measurements of
the groups of step 8a that are not in the shared group, with their misses in measurement uncertainties.
Run common_group.py first. This check writes <out>/check_by_source.csv.
usage (from k_ranges): python -m checks.check_common_group [--out DIR]   (default DIR: results/common_group; the test:
       results/common_group_test)
"""
import argparse
import itertools
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
from scipy.optimize import linprog

from standard import common_group
from minimal import core
from minimal import fit_test
from minimal import parameter_space as space
from standard import start_point

SAME_LIMIT = 1e-9
TOLERANCE = 1e-12


def subset_fits(miss, S, u, low, high, subset):
    """Return True when a point inside [low, high] fits every measurement of subset in the linear model."""
    k = list(subset)
    result = linprog(np.zeros(S.shape[1]), A_ub=np.vstack([S[k], -S[k]]),
                     b_ub=np.concatenate([u[k] - miss[k], u[k] + miss[k]]), bounds=list(zip(low, high)),
                     method="highs")
    return result.status == 0


def check_code():
    """Return the number of measurements of start_point.largest_group_in_every, of a search over all subsets, and of
    the group of each mechanism alone (start_point.largest_group) on a known problem. With this seed, the shared group is smaller
    than the group of each mechanism alone, thus the check sees the condition "in every mechanism"."""
    rng = np.random.default_rng(3)
    count, n = 10, 2
    misses = [rng.normal(scale=0.8, size=count) for _ in range(2)]
    slopes = [rng.normal(size=(count, n)) for _ in range(2)]
    u = np.full(count, 0.5)
    low, high = np.full(n, -1.0), np.full(n, 1.0)
    _, flags, found, _ = start_point.largest_group_in_every(misses, slopes, u, [low, low], [high, high], radius=1.0)
    found_fits = all(subset_fits(miss, S, u, low, high, np.nonzero(flags)[0]) for miss, S in zip(misses, slopes))
    best = 0
    for size in range(count, 0, -1):
        if any(all(subset_fits(miss, S, u, low, high, subset) for miss, S in zip(misses, slopes))
               for subset in itertools.combinations(range(count), size)):
            best = size
            break
    alone = [start_point.largest_group(miss, S, u, low, high, radius=1.0)[2] for miss, S in zip(misses, slopes)]
    return found, found_fits, best, alone


def main(out):
    found, found_fits, best, alone = check_code()
    passed = found == best and found_fits
    print(f"1. the code: largest_group_in_every {found} measurements (they fit in each mechanism: {found_fits}), search "
          f"over all subsets {best} -> {'pass' if passed else 'FAIL'}; the group of each mechanism alone {alone}",
          flush=True)
    if not (out / "group.csv").exists():
        print("no results of common_group.py in this folder; checks 2 to 6 are not done")
        print("all checks pass" if passed else "some checks FAIL")
        return
    parameters = pd.read_csv(space.OUT / "parameters.csv")
    measurements = pd.read_csv(core.MEASUREMENTS)
    u = measurements.uncertainty_2sigma.to_numpy()
    ln_measured = np.log(measurements.delay_s.to_numpy())
    exact = dict(float_precision="round_trip")
    group_table = pd.read_csv(out / "group.csv", index_col="row", **exact)
    names = [name for name in core.MECHANISMS if f"in_group {name}" in group_table]
    group = group_table[f"in_group {names[0]}"].to_numpy(bool)
    saved_misses = [group_table[f"miss {name}"].to_numpy() for name in names]

    with ProcessPoolExecutor(max_workers=fit_test.WORKERS) as pool:
        for name, saved in zip(names, saved_misses):
            ridge = np.load(out / f"ridge_{core.core_file(name).stem}.npz")
            point = fit_test.point_of(parameters, name, ridge["parameter_rows"], ridge["start"])
            miss = fit_test.ln_delays(pool, name, [point], measurements)[0] - ln_measured
            same = float(np.nanmax(np.abs(miss - saved)))
            ok = same <= SAME_LIMIT
            passed &= ok
            print(f"2. {name}: new simulation against the saved misses: largest difference {same:.1e} -> "
                  f"{'pass' if ok else 'FAIL'}", flush=True)
    fit_all = start_point.fits_in_every(saved_misses, u)
    ok = np.array_equal(group, fit_all) and all(np.array_equal(group, group_table[f"in_group {n}"].to_numpy(bool))
                                                for n in names)
    passed &= ok
    print(f"3. the shared group has {int(group.sum())} measurements; of them {int((group & fit_all).sum())} fit in "
          f"every mechanism; measurements that fit in every mechanism outside the group {int((fit_all & ~group).sum())}"
          f" -> {'pass' if ok else 'FAIL'}")
    state = np.load(out / "state.npz")
    history, excesses = state["history"], state["excesses"]
    better = (np.diff(history) > 0) | ((np.diff(history) == 0) & (np.diff(excesses) < 0))
    passed &= bool(better.all())
    print(f"4. measurements that fit in every mechanism by kept round {history.tolist()}, total excess "
          f"{np.round(excesses, 1).tolist()} -> {'pass' if better.all() else 'FAIL'}; solver gap in the last kept "
          f"round {state['gaps'][-1]:.1%}")
    own = {name: group_table[f"in_own_group {name}"].to_numpy(bool) for name in names}
    in_all_own = np.logical_and.reduce(list(own.values()))
    ok = group.sum() >= in_all_own.sum()
    passed &= ok
    print(f"5. the shared group {int(group.sum())}, the measurements in all the groups of step 8a "
          f"{int(in_all_own.sum())} ({int((in_all_own & group).sum())} of them in the shared group) -> "
          f"{'pass' if ok else 'FAIL'}")
    points = pd.read_csv(out / "start_point.csv", **exact)
    inside = ((points.start >= points.allowed_low - TOLERANCE) & (points.start <= points.allowed_high + TOLERANCE)).all()
    contains = True
    for name in names:
        r = np.load(out / f"ridge_{core.core_file(name).stem}.npz")
        z_own = r["Vt"] @ ((r["own_start"] - r["start"]) / (r["allowed_high"] - r["allowed_low"]))
        contains &= bool((r["z_low"] <= TOLERANCE).all() and (r["z_high"] >= -TOLERANCE).all()
                         and (r["z_low"] <= z_own + TOLERANCE).all() and (z_own <= r["z_high"] + TOLERANCE).all())
    passed &= bool(inside and contains)
    print(f"6. start points inside the allowed box -> {'pass' if inside else 'FAIL'}; each region contains both start "
          f"points of its mechanism -> {'pass' if contains else 'FAIL'}")

    columns = {("", "measurements of the source"): group_table.source.value_counts(),
               ("shared group", "in group"): pd.Series(group, index=group_table.index).groupby(group_table.source).sum()}
    for name, saved in zip(names, saved_misses):
        columns[(name, "in own group (8a)")] = pd.Series(own[name], index=group_table.index).groupby(
            group_table.source).sum()
        lost = own[name] & ~group
        scaled = pd.Series(np.abs(saved) / u, index=group_table.index)[lost]
        columns[(name, "in own group, not shared")] = pd.Series(lost, index=group_table.index).groupby(
            group_table.source).sum()
        columns[(name, "largest miss of these (u)")] = scaled.groupby(group_table.source[lost]).max()
    by_source = pd.DataFrame(columns).sort_values(("", "measurements of the source"), ascending=False)
    by_source.to_csv(out / "check_by_source.csv")
    print("\nreported, not a limit: the groups by source (the misses are at the start points of the shared group; u "
          "is the measurement uncertainty)")
    print(by_source.round(2).to_string())
    print("all checks pass" if passed else "some checks FAIL")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=lambda path: core.HERE / path, default=common_group.OUT)
    main(parser.parse_args().out)
