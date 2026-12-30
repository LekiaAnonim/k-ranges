"""The group file of the shared measurements, for the walk to the corners and the verified range.

The test of shared_measurements.py gives the shared measurements of one mechanism: the measurements that every largest
group contains. The walk to the corners (walk_to_corners.py) and the verified range (main.write_verified_ranges) read
the group and the start point from <out>/<mechanism>_group.npz. This module writes that file for the shared
measurements, in the out folder of the job, so that the walk finds the range of the shared measurements.

The start point must be a point where every shared measurement fits, because the walk starts in the feasible set.
The module uses the known points of the test (the points of direct simulation in
<mechanism>_shared_measurements.npz). When more than one known point fits every shared measurement, it uses the point
where the largest |miss| / u over the shared measurements is smallest, because that point is the furthest inside.
The group of the file is the shared set, not the set of the measurements that fit at the start point. When more
measurements fit at the start point, the module prints them; the walk keeps only the shared measurements inside.

The start point must also satisfy the rows of the priors, as the start point of step 8.1 does. A known point can break
a row by a very small amount: the rows of the temperature-exponent floor now use the exact exponent, and the points of
an earlier run were held at a floor that used a central difference of the published ln k (about 1e-8 different). Thus
the module does what step 8.1 does for its start point (main.find_largest_group). It finds the breaks of the laws
between the grid temperatures (law_cuts.failures_at) and adds their temperatures to the laws (law_cuts.add). Then it
moves the point to the nearest point of the allowed box that satisfies the rows (global_start.nearest_allowed). It
repeats this until the point breaks no law, at most law_cuts.MOST_ROUNDS times. Direct simulation at the moved point
then tests that every shared measurement still fits. The linear program of the move asks for rows that hold with
SOLVER_TOLERANCE to spare: HiGHS counts a row as satisfied when it is broken by less than its primal feasibility
tolerance, thus without this amount the program returns a point that breaks a row by about 1e-8 unchanged.

The file has the same arrays as the file of step 8.1 (main.find_largest_group). history is empty, because no group
search made this group. The module also copies <mechanism>_allowed.csv from the folder of the test when it exists, so
that the walk has the same allowed limits as the test.

run (from k_ranges): K_RANGES_JOB=JOB python -m minimal.shared_group FOLDER_OF_THE_TEST
    with the mechanism in run.selected_mechanisms (the first one). FOLDER_OF_THE_TEST is the out folder of the job of
    shared_measurements.py, for example results_physical_a4_laptop/minimal.
"""
import argparse
import shutil
from pathlib import Path

import numpy as np
import pandas as pd

from minimal import core
from minimal import fit_test
from minimal import global_start as gs
from minimal import job
from minimal import law_cuts
from minimal import problem as pr
from minimal import widen_allowed
from minimal.main import save_whole

# The primal feasibility tolerance of HiGHS (its default value).
SOLVER_TOLERANCE = 1e-7


def start_of_shared(problem, points, misses, shared):
    """Return the index of the known point where every shared measurement fits and the largest |miss| / u over the
    shared measurements is smallest. Raise an error when no known point fits every shared measurement."""
    ratio = np.abs(misses[:, shared]) / problem.u[shared]
    inside = np.flatnonzero(np.all(ratio <= 1.0, axis=1))
    if len(inside) == 0:
        raise SystemExit("no known point fits every shared measurement; the walk has no start point")
    return int(inside[np.argmin(ratio[inside].max(axis=1))])


def start_under_the_laws(problem, start, log):
    """Return the start point moved to satisfy the rows of the priors and the laws between the grid temperatures, as
    in step 8.1. problem has the allowed limits of the walk."""
    for _ in range(law_cuts.MOST_ROUNDS + 1):
        rows = problem.prior_rows
        found = law_cuts.failures_at(problem, start)
        if found.empty and rows.holds_at(start)[0]:
            return start
        if not found.empty:
            added = law_cuts.add(problem.name, found, "start point of the shared measurements")
            log(law_cuts.described(problem.name, found, added))
            law_cuts.renewed(problem)
            rows = problem.prior_rows
        moved = gs.nearest_allowed(problem, start, rows.G, rows.h - SOLVER_TOLERANCE)
        if moved is None:
            raise SystemExit("no point of the allowed box satisfies the rows of the priors")
        log(f"the start point moves by at most {np.max(np.abs(moved - start) / problem.width):.1e} of the allowed "
            f"width to satisfy the rows of the priors")
        start = moved
    raise SystemExit(f"the start point still breaks a law after {law_cuts.MOST_ROUNDS} rounds")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("folder", help="the out folder of the job of shared_measurements.py")
    options = parser.parse_args()
    source = job.path_of(options.folder)
    name = job.setting("run", "selected_mechanisms")[0]
    stem = core.core_file(name).stem
    saved = np.load(Path(source) / f"{stem}_shared_measurements.npz")
    shared = saved["shared"].astype(bool)
    problem = pr.problem_of(name, saved["parameter_rows"], saved["measurement_rows"])

    k = start_of_shared(problem, saved["points"], saved["misses"], shared)
    start, miss = saved["points"][k], saved["misses"][k]
    allowed = Path(source) / f"{stem}_allowed.csv"
    if allowed.exists():
        widen_allowed.apply(problem, pd.read_csv(allowed))
    moved = start_under_the_laws(problem, start, lambda text: print(f"{name}: {text}", flush=True))
    if not np.array_equal(moved, start):
        with fit_test.simulation_pool() as pool:
            miss = pr.misses(pool, problem, moved)[0]
        if not pr.fits(miss, problem)[shared].all():
            raise SystemExit("a shared measurement does not fit at the moved start point")
        start = moved
    fit = pr.fits(miss, problem)
    out = job.OUT
    out.mkdir(parents=True, exist_ok=True)
    save_whole(out / f"{stem}_group.npz", parameter_rows=saved["parameter_rows"],
               measurement_rows=saved["measurement_rows"], start=start, group=shared, miss=miss,
               history=np.zeros(0, dtype=int))
    print(f"{name}: the group has the {int(shared.sum())} shared measurements of {len(shared)}; the start point is "
          f"{saved['labels'][k]} of the test, where {int(fit.sum())} measurements fit and the largest |miss| / u of "
          f"the group is {np.max(np.abs(miss[shared]) / problem.u[shared]):.4f}; written {out / f'{stem}_group.npz'}",
          flush=True)
    extra = np.flatnonzero(fit & ~shared)
    if len(extra):
        print(f"{name}: {len(extra)} more measurements fit at the start point but are not shared; they are not in "
              f"the group: rows {saved['measurement_rows'][extra].tolist()}", flush=True)
    if allowed.exists():
        shutil.copy(allowed, out / allowed.name)
        print(f"{name}: copied the allowed limits {allowed.name}", flush=True)


if __name__ == "__main__":
    main()
