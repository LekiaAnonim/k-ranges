"""Gate test of the refine loop (PLAN.md, "Steps 8 to 10 as one refine loop"): can the loop start from the allowed
box?

The test does bound tightening on one box, with no cuts:
  1. The first box is the allowed box of the active parameters of one mechanism. A point of a box has the
     coordinates w in [-1, 1]^n, with p = middle + half_width w.
  2. Each round has 3 x T(n) training samples in the box, T(n) = (n + 1)(n + 2) / 2, and held-back samples (one
     sample in HELD_BACK_EVERY). The samples are uniform random points of the box. The samples of earlier rounds
     that are inside the box stay; new samples fill the box to the count. Direct simulation gives the miss of each
     measurement of the group at each sample.
  3. The quadratics, epsilon (the largest held-back error of each quadratic) and the Shor relaxation are those of
     step 10 (minimal/proven_range.py). The lowest and the highest w_k of the relaxation give the outer bounds of
     each parameter k in the box.
  4. The next box goes from the outer bounds, moved outward by BOUND_MARGIN of the allowed width. The test stops
     after MOST_ROUNDS rounds, at BUDGET simulations, or when no width of the box decreases by more than
     LEAST_DECREASE.
Because the first box is the allowed box, each box contains every point of F if epsilon is a bound on the error of
the quadratics. The known fitting points test this: the start point of step 8, the verified end points of step 9 and
the face points of step 10 that fit the group in direct simulation (checks/check_ends_and_faces.py). The test
simulates the face points again. A known fitting point outside a box shows that epsilon is not a bound.

The decision rule is in PLAN.md. This check writes into <out>/gate_bound_tightening/:
  rounds.csv (one row per round), widths.csv (one row per round and parameter), samples.npz (all samples, misses
  and held-back flags) and known_points.npz.
run (from k_ranges): K_RANGES_JOB=JOB_FILE python -m checks.gate_bound_tightening [MECHANISM]
"""
import sys
import time

import cvxpy as cp
import numpy as np
import pandas as pd

from minimal import core
from minimal import fit_test
from minimal import job
from minimal import problem as pr
from minimal import proven_range
from minimal import walk_to_corners

SAMPLES_PER_TERM = 3
HELD_BACK_EVERY = 5
MOST_ROUNDS = 5
BUDGET = 1_000_000
LEAST_DECREASE = 0.05
# 100 times the solver tolerance, as BOUND_TOLERANCE of step 10
BOUND_MARGIN = 1e-6
SEED = 20261210


def known_fitting_points(pool, problem, out):
    """Return the known fitting points and their source: the start point, the verified end points and the face
    points of step 10 that fit (face points are simulated again; a face point that does not fit now is left out)."""
    group = np.load(out / f"{problem.stem}_group.npz")
    verified = np.load(out / f"{problem.stem}_verified_points.npz")
    points, sources = [group["start"]], ["start"]
    points += list(verified["point"])
    sources += ["verified end"] * len(verified["point"])
    faces = pd.read_csv(out / "faces_check.csv")
    faces = faces[(faces.mechanism == problem.name) & faces.group_fits]
    if len(faces):
        proven = pd.read_csv(out / f"{problem.stem}_proven.csv")
        region = np.load(out / f"{problem.stem}_region.npz")
        wider = problem.u + region["epsilon"]
        face_points = []
        for _, face in faces.iterrows():
            k = int(np.flatnonzero(proven.parameter_row.to_numpy() == face.parameter_row)[0])
            sign = -1.0 if face.side == "low" else 1.0
            program, w = proven_range.relaxation(region["c"], region["b"], region["A"], wider,
                                                 np.zeros(len(problem.rows)), [lambda v, k=k, s=sign: v[k] == s])
            program.solve(solver=cp.CLARABEL)
            face_points.append(region["middle"] + region["half"] * np.clip(w.value, -1.0, 1.0))
        miss = pr.misses(pool, problem, np.array(face_points))
        fit = np.all(pr.fits(miss, problem), axis=1)
        print(f"{problem.name}: {int(fit.sum())} of {len(fit)} face points fit again in direct simulation", flush=True)
        points += [p for p, f in zip(face_points, fit) if f]
        sources += ["face point"] * int(fit.sum())
    return np.array(points), np.array(sources)


def outer_bounds(c, b, A, wider, n):
    """Return the lowest and the highest w_k of the relaxation for each k, and the status of each solve."""
    low, high, statuses = np.full(n, np.nan), np.full(n, np.nan), []
    for k in range(n):
        for sign, bounds in ((1.0, low), (-1.0, high)):
            program, w = proven_range.relaxation(c, b, A, wider, sign * np.eye(n)[k])
            program.solve(solver=cp.CLARABEL)
            statuses.append(program.status)
            if program.status in proven_range.FEASIBLE:
                bounds[k] = w.value[k]
    return low, high, statuses


def main(name):
    out = job.OUT
    folder = out / "gate_bound_tightening"
    folder.mkdir(exist_ok=True)
    rng = np.random.default_rng(SEED)
    problem, _ = walk_to_corners.group_problem(name, out)
    verified = pd.read_csv(out / f"{problem.stem}_verified.csv")
    assert (verified.parameter_row.to_numpy() == problem.rows).all(), "verified.csv is not in the order of the problem"
    verified_width = (verified.verified_high - verified.verified_low).to_numpy()
    n = len(problem.rows)
    training = SAMPLES_PER_TERM * (n + 1) * (n + 2) // 2
    total = int(np.ceil(training * HELD_BACK_EVERY / (HELD_BACK_EVERY - 1)))
    low, high = problem.low.copy(), problem.high.copy()
    samples, misses, held_back = np.empty((0, n)), np.empty((0, len(problem.u))), np.empty(0, dtype=bool)
    rounds, widths, simulations = [], [], 0
    with fit_test.simulation_pool() as pool:
        known, sources = known_fitting_points(pool, problem, out)
        simulations += int(np.sum(sources == "face point")) * len(problem.u)
        np.savez_compressed(folder / "known_points.npz", point=known, source=sources)
        for round_number in range(MOST_ROUNDS):
            started = time.perf_counter()
            inside = np.all((samples >= low) & (samples <= high), axis=1)
            new_count = max(total - int(inside.sum()), 0)
            if simulations + new_count * len(problem.u) > BUDGET:
                print(f"round {round_number}: the budget of {BUDGET} simulations stops the test", flush=True)
                break
            new = low + (high - low) * rng.random((new_count, n))
            print(f"{name}, round {round_number}: {int(inside.sum())} samples stay, {new_count} new samples x "
                  f"{len(problem.u)} measurements", flush=True)
            new_miss = pr.misses(pool, problem, new) if new_count else np.empty((0, len(problem.u)))
            simulations += new_count * len(problem.u)
            new_held = (np.arange(new_count) + len(samples)) % HELD_BACK_EVERY == 0
            samples, misses = np.vstack([samples, new]), np.vstack([misses, new_miss])
            held_back = np.concatenate([held_back, new_held])
            np.savez_compressed(folder / "samples.npz", point=samples, miss=misses, held_back=held_back)
            inside = np.all((samples >= low) & (samples <= high), axis=1)
            middle, half = (low + high) / 2, (high - low) / 2
            w = (samples[inside] - middle) / half
            c, b, A, epsilon = proven_range.fitted_quadratics(w, misses[inside], held_back[inside])
            w_low, w_high, statuses = outer_bounds(c, b, A, problem.u + epsilon, n)
            solved = not np.isnan(w_low).any() and not np.isnan(w_high).any()
            if solved:
                margin = BOUND_MARGIN * problem.width
                next_low = np.maximum(middle + half * w_low - margin, low)
                next_high = np.minimum(middle + half * w_high + margin, high)
            else:
                next_low, next_high = low, high
            outside_known = ~np.all((known >= next_low) & (known <= next_high), axis=1)
            ratio = epsilon / problem.u
            failed = np.isnan(misses[inside]).sum()
            rounds.append({"mechanism": name, "round": round_number, "samples_in_box": int(inside.sum()),
                           "new_samples": new_count, "simulations_so_far": simulations,
                           "failed_simulations_in_box": int(failed),
                           "epsilon_over_u_median": np.median(ratio), "epsilon_over_u_90": np.percentile(ratio, 90),
                           "epsilon_over_u_largest": ratio.max(), "solves_not_optimal":
                           int(sum(s not in proven_range.FEASIBLE for s in statuses)),
                           "known_points_outside_next_box": int(outside_known.sum()),
                           "known_sources_outside": " ".join(sorted(set(sources[outside_known]))),
                           "seconds": time.perf_counter() - started})
            for k in range(n):
                widths.append({"mechanism": name, "round": round_number, "parameter_row": problem.rows[k],
                               "key": verified.key[k], "kind": verified.kind[k],
                               "box_over_allowed": (high[k] - low[k]) / problem.width[k],
                               "next_box_over_allowed": (next_high[k] - next_low[k]) / problem.width[k],
                               "next_box_over_verified": (next_high[k] - next_low[k]) / verified_width[k],
                               "next_low": next_low[k], "next_high": next_high[k],
                               "verified_low": verified.verified_low[k], "verified_high": verified.verified_high[k]})
            pd.DataFrame(rounds).to_csv(folder / "rounds.csv", index=False, float_format=core.FULL_PRECISION)
            pd.DataFrame(widths).to_csv(folder / "widths.csv", index=False, float_format=core.FULL_PRECISION)
            last = pd.DataFrame(widths)
            last = last[last["round"] == round_number]
            print(pd.DataFrame(rounds).iloc[-1].to_string(), flush=True)
            print("next box / allowed width: median "
                  f"{last.next_box_over_allowed.median():.3f}, largest {last.next_box_over_allowed.max():.3f}; "
                  f"next box / verified width: median {last.next_box_over_verified.median():.2f}, "
                  f"largest {last.next_box_over_verified.max():.2f}\n", flush=True)
            if not solved or outside_known.any():
                print("The test stops: a relaxation failed or a known fitting point is outside the next box.")
                break
            decrease = 1 - (next_high - next_low) / (high - low)
            low, high = next_low, next_high
            if decrease.max() <= LEAST_DECREASE:
                print(f"The test stops: no width decreased by more than {LEAST_DECREASE}.")
                break


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "GRI-Mech 3.0")
