"""This is the check of two corrections for the walk with the rows of the priors.

1. The presolve retry (walk_to_corners.solved). The file checks/data/walk_lp_presolve_infeasible.npz holds one linear
   program of the walk of GRI-Mech 3.0 with the priors (parameter 1, low corner, round 14). The step s = 0 satisfies
   every row of this program, but HiGHS with its presolve finds it infeasible. walk_to_corners.solved must solve it,
   and its solution must satisfy every row and every bound within FEASIBLE_LIMIT. The check also reports whether
   HiGHS with presolve still finds the program infeasible; when a new HiGHS solves it, the retry is not used, and the
   check still passes.
2. The rounding of the anchor weights (priors.linear_ln_k). With the job file of the run, the priors of the group of
   step 8.1 must have no coefficient in G with a size between 0 and priors.ROUNDING. When the active parameters do not
   change H + O2 <=> O + OH at 1437 K or at 2554 K, the two network slope rows between these anchors must be fixed rows
   (not rows of G). Before the correction, one of these rows had a coefficient of -1.74e-14 and was a row of G that
   failed at every point. A fixed row can fail; the check prints it, because no step of the walk can change it.
usage (from k_ranges): K_RANGES_JOB=minimal/jobs/physical_gri_laptop.yaml python -m checks.check_presolve_retry
"""
from pathlib import Path

import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog

from minimal import job
from minimal import priors as prior_laws
from minimal import walk_to_corners as wc

HERE = Path(__file__).resolve().parent
PROGRAM_FILE = HERE / "data" / "walk_lp_presolve_infeasible.npz"
FEASIBLE_LIMIT = 1e-7
MECHANISM = "GRI-Mech 3.0"
SLOPE_KEY = "H + O2 <=> O + OH"
SLOPE_ANCHORS = ("1437.25", "2554")


def check_presolve_retry():
    """Return True when walk_to_corners.solved solves the saved program and its solution is feasible."""
    saved = np.load(PROGRAM_FILE)
    A_ub = sp.csr_matrix((saved["A_data"], saved["A_indices"], saved["A_indptr"]), shape=tuple(saved["A_shape"]))
    A_ub = A_ub.toarray()
    objective, b_ub, bounds = saved["objective"], saved["b_ub"], [tuple(b) for b in saved["bounds"]]
    plain = linprog(objective, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
    print(f"1. HiGHS with presolve: status {plain.status} ({plain.message.strip()})")
    lower, upper = np.array([b[0] for b in bounds]), np.array([b[1] for b in bounds])
    # the unknowns are (s, e): the step and the excess of each measurement. At s = 0, e is the excess at p, which is
    # the upper bound of e.
    zero_step = np.concatenate([np.zeros(int(saved["n_step"])), upper[int(saved["n_step"]):]])
    zero_holds = bool(np.all(A_ub @ zero_step <= b_ub + FEASIBLE_LIMIT))
    print(f"   the step s = 0, with each excess at its value at p, satisfies every row: {zero_holds}")
    try:
        result = wc.solved(objective, A_ub, b_ub, bounds)
    except RuntimeError as error:
        print(f"   FAIL: walk_to_corners.solved raises: {error}")
        return False
    row_excess = float(np.max(A_ub @ result.x - b_ub))
    bound_excess = float(max(np.max(lower - result.x), np.max(result.x - upper)))
    passed = row_excess <= FEASIBLE_LIMIT and bound_excess <= FEASIBLE_LIMIT
    print(f"   walk_to_corners.solved: objective {result.fun:.6g}; largest row excess {row_excess:.2e}, largest bound "
          f"excess {bound_excess:.2e} -> {'pass' if passed else 'FAIL'}")
    return passed


def check_rounding():
    """Return True when no coefficient of G is a rounding error and the H + O2 slope rows on fixed anchors are fixed."""
    problem, _ = wc.group_problem(MECHANISM, job.OUT)
    priors = prior_laws.priors_of(problem)
    sizes = np.abs(priors.G)
    tiny = int(np.sum((sizes > 0) & (sizes < prior_laws.ROUNDING)))
    print(f"2. {len(priors.h)} rows in G, {len(priors.fixed_rows)} fixed rows; coefficients of G between 0 and "
          f"{prior_laws.ROUNDING:g}: {tiny}")
    passed = tiny == 0
    table = problem.parameters.loc[problem.rows]
    active_anchors = {f"{t:g}" for t in table[(table.key == SLOPE_KEY) & (table.kind == "ln k")].anchor_K}
    def is_slope_row(name):
        return name.startswith("network slope") and SLOPE_KEY in name and all(a in name for a in SLOPE_ANCHORS)

    slope_rows = [name for name in priors.names if is_slope_row(name)]
    fixed_slope = [(name, value) for name, _, value in priors.fixed_rows if is_slope_row(name)]
    print(f"   active anchors of {SLOPE_KEY}: {sorted(active_anchors) or 'none'}")
    print(f"   network slope rows {SLOPE_ANCHORS[0]}-{SLOPE_ANCHORS[1]} K in G: {len(slope_rows)}; fixed: "
          f"{len(fixed_slope)}")
    for name, value in fixed_slope:
        print(f"     fixed: {name.split(', ')[-1]}, published value - bound {value:+.3f} "
              f"({'fails' if value > 0 else 'holds'})")
    if not active_anchors.intersection(SLOPE_ANCHORS):
        if slope_rows or len(fixed_slope) != 2:
            print("   FAIL: the anchors are not active, thus both slope rows must be fixed rows")
            passed = False
    print(f"   -> {'pass' if passed else 'FAIL'}")
    return passed


def main():
    results = [check_presolve_retry(), check_rounding()]
    print("all checks pass" if all(results) else "a check FAILS")
    raise SystemExit(0 if all(results) else 1)


if __name__ == "__main__":
    main()
