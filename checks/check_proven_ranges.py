"""This is the check of step 10.

On the hand-worked example of check_verified_ranges.py (two parameters, three measurements, a grid of 21 x 21 direct
simulations), the true answer is known. For each mechanism, the check runs step 9 and then step 10 from one piece.

1. Each verified range is inside its proven range.
2. Each proven range contains the value of every grid point where the whole group fits (the shortfall is 0).
3. Each face of the final region that is inside the allowed box passes its test, and each solve is optimal.
Reported: at each bound, the relaxation gives a point. Direct simulation at this point gives the surrogate error
there, and the report gives it as a fraction of epsilon (the condition of the proof is a fraction of at most 1).

With --proven, the check also reads the results of proven_ranges.py (for example the laptop test) and applies check
1 and the report of the surrogate error at each bound to each mechanism there.
The check writes results/proven_ranges_check/check.csv (and laptop_check.csv with --proven).
usage (from k_ranges): python -m checks.check_proven_ranges [MECHANISM ...] [--region DIR --verified DIR --proven DIR]
"""
import argparse
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

from checks import check_verified_ranges as cvr
from minimal import core
from minimal import fit_test
from minimal import parameter_space as space
from standard import proven_ranges as pr
from standard import verified_ranges as vr

OUT = core.RESULTS / "proven_ranges_check"


def error_at_bounds(pool, problem, pieces, epsilon, points, piece_of_point):
    """Return, for each point, the largest surrogate error of the group at the point as a fraction of epsilon of its
    piece (direct simulation against the quadratic of the piece)."""
    ln_tau, _ = vr.simulate_points(pool, problem, np.array(points))
    fractions = []
    for p, ln, j in zip(points, ln_tau, piece_of_point):
        miss, _ = vr.surrogate_misses(problem, pieces[j], p)
        error = np.abs(miss + problem.ln_measured[problem.group] - ln[problem.group])
        fractions.append(float(np.max(error / epsilon[j])))
    return fractions


def hand_example(pool, names, parameters, measurements):
    table, all_pass = [], True
    for name in names:
        problem, pieces, verified, growths, finished, a, b, members = cvr.example(pool, name, parameters, measurements)
        pieces, ends, failed, proof_growths, not_optimal, epsilon, holds = pr.proven(pool, problem, pieces,
                                                                     log=lambda text: print(f"{name}:{text}", flush=True))
        keys = sorted(ends)
        fractions = dict(zip(keys, error_at_bounds(pool, problem, pieces, epsilon, [ends[k][1] for k in keys],
                                                   [ends[k][2] for k in keys])))
        grid_values = [a[np.nonzero(members)[0]], b[np.nonzero(members)[1]]]
        for k in range(2):
            proven_low, proven_high = ends[(k, 1)][0], ends[(k, -1)][0]
            verified_low, verified_high = verified[(k, 1)][0][k], verified[(k, -1)][0][k]
            inside = proven_low <= verified_low and verified_high <= proven_high
            shortfall = max(0.0, proven_low - grid_values[k].min(), grid_values[k].max() - proven_high)
            passed = inside and shortfall == 0 and not failed and not not_optimal and holds
            all_pass &= passed
            row = cvr.PARAMETER_ROWS[k]
            table.append({"mechanism": name, "parameter_row": row, "kind": parameters.kind[row],
                          "key": parameters.key[row], "verified_low": verified_low, "verified_high": verified_high,
                          "proven_low": proven_low, "proven_high": proven_high,
                          "grid_lowest_that_fits": grid_values[k].min(), "grid_highest_that_fits": grid_values[k].max(),
                          "verified_inside_proven": inside, "shortfall": shortfall, "faces_failed": len(failed),
                          "solves_not_optimal": len(not_optimal), "pieces": len(pieces),
                          "growths_step_10": proof_growths, "condition_holds_at_bounds": holds,
                          "error_at_low_bound_of_epsilon": fractions[(k, 1)],
                          "error_at_high_bound_of_epsilon": fractions[(k, -1)], "pass": passed})
            print(f"  {parameters.kind[row]} {parameters.key[row]}: verified {verified_low:.4f} to {verified_high:.4f}; "
                  f"proven {proven_low:.4f} to {proven_high:.4f}; grid points that fit {grid_values[k].min():.4f} to "
                  f"{grid_values[k].max():.4f}; shortfall {shortfall:.4f}; faces that fail {len(failed)}; surrogate "
                  f"error at the bounds {fractions[(k, 1)]:.2f} and {fractions[(k, -1)]:.2f} of epsilon; "
                  f"{'PASS' if passed else 'FAIL'}", flush=True)
    pd.DataFrame(table).to_csv(OUT / "check.csv", index=False, float_format=core.FULL_PRECISION)
    return all_pass


def results_of_step_10(pool, region_dir, verified_dir, proven_dir, parameters, measurements):
    table, all_pass = [], True
    for name in core.MECHANISMS:
        stem = core.core_file(name).stem
        path = proven_dir / f"{stem}_proven.csv"
        if not path.exists():
            continue
        proven_table = pd.read_csv(path)
        problem = vr.problem_of(name, parameters, measurements, region_dir)
        pieces = vr.load_pieces(proven_dir / f"{stem}_pieces.npz", problem)
        bounds = np.load(proven_dir / f"{stem}_bounds.npz")
        fractions = error_at_bounds(pool, problem, pieces, list(bounds["epsilon"]), list(bounds["point"]),
                                    list(bounds["piece"]))
        by_key = {(int(k), int(s)): f for k, s, f in zip(bounds["parameter"], bounds["side"], fractions)}
        for k, row in enumerate(proven_table.itertuples()):
            inside = row.proven_low <= row.verified_low and row.verified_high <= row.proven_high
            all_pass &= inside
            table.append({"mechanism": name, "parameter_row": row.parameter_row, "kind": row.kind, "key": row.key,
                          "verified_low": row.verified_low, "verified_high": row.verified_high,
                          "proven_low": row.proven_low, "proven_high": row.proven_high,
                          "verified_factor": getattr(row, "verified_factor", np.nan),
                          "proven_factor": getattr(row, "proven_factor", np.nan), "verified_inside_proven": inside,
                          "error_at_low_bound_of_epsilon": by_key.get((k, 1), np.nan),
                          "error_at_high_bound_of_epsilon": by_key.get((k, -1), np.nan), "proven": row.proven})
        part = pd.DataFrame(table[-len(proven_table):])
        print(f"{name}: verified inside proven for {int(part.verified_inside_proven.sum())} of {len(part)} parameters; "
              f"proof complete {bool(part.proven.all())}; largest surrogate error at a bound "
              f"{np.nanmax(part[['error_at_low_bound_of_epsilon', 'error_at_high_bound_of_epsilon']].to_numpy()):.2f} "
              f"of epsilon", flush=True)
        print(part[["parameter_row", "kind", "verified_low", "verified_high", "proven_low", "proven_high",
                    "verified_factor", "proven_factor"]].round(4).to_string(index=False), flush=True)
    pd.DataFrame(table).to_csv(OUT / "laptop_check.csv", index=False, float_format=core.FULL_PRECISION)
    return all_pass


def main(names, region_dir=None, verified_dir=None, proven_dir=None):
    OUT.mkdir(parents=True, exist_ok=True)
    parameters = pd.read_csv(space.OUT / "parameters.csv")
    measurements = pd.read_csv(core.MEASUREMENTS)
    with ProcessPoolExecutor(max_workers=fit_test.WORKERS) as pool:
        all_pass = hand_example(pool, names, parameters, measurements)
        if proven_dir is not None:
            all_pass &= results_of_step_10(pool, region_dir, verified_dir, proven_dir, parameters, measurements)
    print("all checks pass" if all_pass else "some checks FAIL", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("mechanisms", nargs="*", default=list(core.MECHANISMS))
    parser.add_argument("--region", type=lambda path: core.HERE / path, default=None)
    parser.add_argument("--verified", type=lambda path: core.HERE / path, default=None)
    parser.add_argument("--proven", type=lambda path: core.HERE / path, default=None)
    arguments = parser.parse_args()
    main(arguments.mechanisms, arguments.region, arguments.verified, arguments.proven)
