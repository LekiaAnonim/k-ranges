"""Gate test of the refine loop, option 1 (PLAN.md, "Steps 8 to 10 as one refine loop"): a box that starts near the
fitting points and grows until no point of F can leave it.

The test uses one box and no cuts. A point of the box has the coordinates w in [-1, 1]^n, with
p = middle + half_width w.
  1. The fitting points are the points where the group fits in direct simulation: the start point of step 8, the
     verified end points of step 9 and the face points of step 10 that fit (checks/check_ends_and_faces.py). Each
     must fit again in direct simulation, within SIMULATION_NOISE. The first box is the smallest box that contains them, made REGION_FACTOR times wider about its middle and cut to the
     allowed box.
  2. The samples come from the step 10 region and from the first gate test (checks/gate_bound_tightening.py), where
     they are inside the box. New uniform samples fill the box to 3 x T(n) samples for the fit and one held-back
     sample in HELD_BACK_EVERY. When the box grows, total x (new volume / volume of the larger box) new samples go
     into the new part only: as many as a uniform fill of the larger box puts there. The old samples stay.
  3. The quadratics, epsilon and the Shor relaxation are those of step 10 (minimal/proven_range.py), with the products
     of the box limits in addition (the RLT conditions, (1 - w_j)(1 - w_k) >= 0 and the other three signs). The
     fitting points are not samples of the fit. Thus they test epsilon: a fitting point where a quadratic is outside
     u + epsilon shows that the quadratics can exclude a point of F.
  4. Each face of the box inside the allowed box passes when the relaxation with w_k = -1 or w_k = 1 has no
     solution. For a face that fails, a local search on the quadratics (SLSQP) starts at the point of the relaxation.
     It finds the point of the face with the smallest largest |q_i| / (u_i + epsilon_i). Direct simulation of the
     group at this point gives one of three results:
       - the group fits: the point is a new fitting point, and the box grows on this side by GROWTH x its width;
       - the group does not fit, but the quadratics fit: the point becomes a sample of the fit (the quadratics are
         wrong at this face, and the next fit uses the point);
       - the quadratics do not fit: the relaxation is loose. This test has no cuts, thus such a face stays failed.
  5. The test stops when every face passes, after MOST_ROUNDS rounds, at BUDGET simulations, or when the same faces
     fail in STALL_ROUNDS rounds in a row with no growth. When every face passes, the relaxation gives the outer
     bounds of each parameter (the proven range of this test), and the guard of step 10 compares them with the
     fitting points.

This check writes into <out>/gate_growing_box/: rounds.csv (one row per round), faces.csv (one row per round and
failed face), bounds.csv (the box of each round and, at the end, the outer bounds), samples.npz and fitting.npz.
run (from k_ranges): K_RANGES_JOB=JOB_FILE python -m checks.gate_growing_box [MECHANISM]
"""
import sys
import time

import cvxpy as cp
import numpy as np
import pandas as pd
from scipy.optimize import minimize

from checks import gate_bound_tightening as first_gate
from minimal import core
from minimal import fit_test
from minimal import job
from minimal import problem as pr
from minimal import proven_range
from minimal import walk_to_corners

REGION_FACTOR = 1.5
GROWTH = 0.5
SAMPLES_PER_TERM = 3
HELD_BACK_EVERY = 5
MOST_ROUNDS = 12
BUDGET = 900_000
STALL_ROUNDS = 3
SEED = 20261211
SIDES = (("low", -1.0), ("high", 1.0))
# in u: a new simulation of a point differs from its first simulation by up to 9e-4 u (the control of check 5,
# checks/check_ends_and_faces.py). Thus a verified end at a largest miss of 0.99999 u can give 1.0001 u again.
SIMULATION_NOISE = 1e-3


def quadratic_values(c, b, A, w):
    """Return q_i(w) for each measurement i."""
    return c + b @ w + np.einsum("ijk,j,k->i", A, w, w)


def relaxation_with_products(c, b, A, wider, objective, extra=()):
    """Return the relaxation of step 10 with the RLT conditions of the box (item 3), and its variable w."""
    program, w = proven_range.relaxation(c, b, A, wider, objective, extra)
    n = len(objective)
    W = next(v for v in program.variables() if v.shape == (n, n))
    rows = cp.reshape(w, (n, 1), order="F") @ np.ones((1, n))
    ones = np.ones((n, n))
    products = [ones - rows - rows.T + W >= 0, ones + rows + rows.T + W >= 0, ones - rows + rows.T - W >= 0]
    return cp.Problem(program.objective, program.constraints + products), w


def best_point_on_face(c, b, A, wider, start, k, sign):
    """Return the point of the face w_k = sign with the smallest largest |q_i| / wider_i that a local search (SLSQP)
    finds from start, and this value."""
    n = len(start)

    def values(x):
        return quadratic_values(c, b, A, x[:-1])

    def slopes(x):
        return b + 2 * np.einsum("ijk,k->ij", A, x[:-1])

    constraints = [{"type": "ineq", "fun": lambda x: x[-1] * wider - values(x),
                    "jac": lambda x: np.hstack([-slopes(x), wider[:, None]])},
                   {"type": "ineq", "fun": lambda x: x[-1] * wider + values(x),
                    "jac": lambda x: np.hstack([slopes(x), wider[:, None]])}]
    bounds = [(-1.0, 1.0)] * n + [(0.0, None)]
    bounds[k] = (sign, sign)
    first = np.clip(start, -1.0, 1.0)
    first[k] = sign
    x0 = np.append(first, np.max(np.abs(quadratic_values(c, b, A, first)) / wider))
    result = minimize(lambda x: x[-1], x0, jac=lambda x: np.eye(n + 1)[-1], bounds=bounds, constraints=constraints,
                      method="SLSQP", options={"maxiter": 500})
    best = np.clip(result.x[:-1], -1.0, 1.0)
    best[k] = sign
    return best, float(np.max(np.abs(quadratic_values(c, b, A, best)) / wider))


def earlier_samples(problem, out):
    """Return the samples of the step 10 region and of the first gate test: points, misses, held-back flags."""
    region = np.load(out / f"{problem.stem}_region.npz")
    points = [region["middle"] + region["half"] * region["w"]]
    misses, held = [region["miss"]], [region["held_back"]]
    first = out / "gate_bound_tightening" / "samples.npz"
    if first.exists():
        saved = np.load(first)
        points.append(saved["point"])
        misses.append(saved["miss"])
        held.append(saved["held_back"])
    return np.vstack(points), np.vstack(misses), np.concatenate(held).astype(bool)


def uniform_outside(rng, low, high, old_low, old_high, count):
    """Return count uniform points of the box [low, high] that are outside the box [old_low, old_high]."""
    found = np.empty((0, len(low)))
    while len(found) < count:
        trial = low + (high - low) * rng.random((4 * count + 16, len(low)))
        outside = ~np.all((trial >= old_low) & (trial <= old_high), axis=1)
        found = np.vstack([found, trial[outside]])
    return found[:count]


def main(name):
    out = job.OUT
    folder = out / "gate_growing_box"
    folder.mkdir(exist_ok=True)
    rng = np.random.default_rng(SEED)
    problem, _ = walk_to_corners.group_problem(name, out)
    n, m = len(problem.rows), len(problem.u)
    total = int(np.ceil(SAMPLES_PER_TERM * (n + 1) * (n + 2) // 2 * HELD_BACK_EVERY / (HELD_BACK_EVERY - 1)))
    samples, misses, held_back = earlier_samples(problem, out)
    rounds, face_rows, bound_rows, simulations = [], [], [], 0
    with fit_test.simulation_pool() as pool:
        fitting, sources = first_gate.known_fitting_points(pool, problem, out)
        fitting_miss = pr.misses(pool, problem, fitting)
        simulations += len(fitting) * m + int(np.sum(sources == "face point")) * m
        largest = np.nanmax(np.abs(fitting_miss) / problem.u, axis=1)
        print(f"{name}: known fitting points simulated again: {int(np.sum(largest <= 1))} fit, "
              f"{int(np.sum((largest > 1) & (largest <= 1 + SIMULATION_NOISE)))} fit within the noise "
              f"(largest miss {largest.max():.6f} u)", flush=True)
        assert np.all(largest <= 1 + SIMULATION_NOISE), "a known fitting point does not fit in direct simulation"
        middle = (fitting.min(axis=0) + fitting.max(axis=0)) / 2
        half = REGION_FACTOR * (fitting.max(axis=0) - fitting.min(axis=0)) / 2
        low_inside, high_inside = middle - half > problem.low, middle + half < problem.high
        low = np.where(low_inside, middle - half, problem.low)
        high = np.where(high_inside, middle + half, problem.high)
        stall, last_failed = 0, None
        for round_number in range(MOST_ROUNDS):
            started = time.perf_counter()
            inside = np.all((samples >= low) & (samples <= high), axis=1)
            new_count = max(total - int(inside.sum()), 0)
            if simulations + new_count * m > BUDGET:
                print(f"round {round_number}: the budget of {BUDGET} simulations stops the test", flush=True)
                break
            if new_count:
                print(f"{name}, round {round_number}: {new_count} new samples x {m} measurements", flush=True)
                new = low + (high - low) * rng.random((new_count, n))
                samples = np.vstack([samples, new])
                misses = np.vstack([misses, pr.misses(pool, problem, new)])
                held_back = np.concatenate([held_back, np.arange(new_count) % HELD_BACK_EVERY == 0])
                simulations += new_count * m
            inside = np.all((samples >= low) & (samples <= high), axis=1)
            failed_in_box = int(np.sum(~np.isfinite(misses[inside])))
            np.savez_compressed(folder / "samples.npz", point=samples, miss=misses, held_back=held_back)
            middle, half = (low + high) / 2, (high - low) / 2
            c, b, A, epsilon = proven_range.fitted_quadratics((samples[inside] - middle) / half, misses[inside],
                                                              held_back[inside])
            wider = problem.u + epsilon
            # item 3: the fitting points test epsilon
            in_box = np.all((fitting >= low) & (fitting <= high), axis=1)
            excluded = [int(np.sum(np.abs(quadratic_values(c, b, A, (p - middle) / half)) > wider))
                        for p in fitting[in_box]]
            # item 4: the face tests
            failed = []
            for k in range(n):
                for side, sign in SIDES:
                    if not (low_inside[k] if side == "low" else high_inside[k]):
                        continue
                    face, w = relaxation_with_products(c, b, A, wider, np.zeros(n),
                                                       [lambda v, k=k, s=sign: v[k] == s])
                    face.solve(solver=cp.CLARABEL)
                    if face.status in proven_range.FEASIBLE:
                        point, value = best_point_on_face(c, b, A, wider, w.value, k, sign)
                        failed.append({"k": k, "side": side, "sign": sign, "w": point, "quadratics": value})
            face_points = np.array([middle + half * f["w"] for f in failed]).reshape(-1, n)
            face_miss = pr.misses(pool, problem, face_points) if len(failed) else np.empty((0, m))
            simulations += len(failed) * m
            grown_low, grown_high = low.copy(), high.copy()
            counts = {"fits": 0, "quadratics wrong": 0, "relaxation loose": 0}
            for f, miss in zip(failed, face_miss):
                group_fits = bool(np.all(pr.fits(miss[None, :], problem)))
                error = np.nanmax(np.abs(quadratic_values(c, b, A, f["w"]) - miss) / problem.u)
                if group_fits:
                    result = "fits"
                    fitting = np.vstack([fitting, middle + half * f["w"]])
                    sources = np.append(sources, f"face round {round_number}")
                    width = high[f["k"]] - low[f["k"]]
                    if f["side"] == "low":
                        grown_low[f["k"]] = max(low[f["k"]] - GROWTH * width, problem.low[f["k"]])
                    else:
                        grown_high[f["k"]] = min(high[f["k"]] + GROWTH * width, problem.high[f["k"]])
                elif f["quadratics"] <= 1 + 1e-6:
                    result = "quadratics wrong"
                    samples = np.vstack([samples, middle + half * f["w"]])
                    misses = np.vstack([misses, miss])
                    held_back = np.append(held_back, False)
                else:
                    result = "relaxation loose"
                counts[result] += 1
                face_rows.append({"round": round_number, "parameter_row": problem.rows[f["k"]], "side": f["side"],
                                  "largest_quadratic_in_wider": f["quadratics"], "result": result,
                                  "largest_miss_in_u": np.nanmax(np.abs(miss) / problem.u),
                                  "largest_quadratic_error_in_u": error})
            ratio = epsilon / problem.u
            rounds.append({"mechanism": name, "round": round_number, "samples_in_box": int(inside.sum()),
                           "new_samples": new_count, "simulations_so_far": simulations,
                           "failed_simulations_in_box": failed_in_box,
                           "epsilon_over_u_median": np.median(ratio), "epsilon_over_u_90": np.percentile(ratio, 90),
                           "epsilon_over_u_largest": ratio.max(), "faces_tested": int(low_inside.sum() +
                                                                                       high_inside.sum()),
                           "faces_failed": len(failed), **{f"faces_{key.replace(' ', '_')}": v
                                                           for key, v in counts.items()},
                           "fitting_points": len(fitting), "fitting_points_excluded_by_quadratics":
                           int(np.sum(np.array(excluded) > 0)), "seconds": time.perf_counter() - started})
            for k in range(n):
                bound_rows.append({"round": round_number, "parameter_row": problem.rows[k], "low": low[k],
                                   "high": high[k], "box_over_allowed": (high[k] - low[k]) / problem.width[k],
                                   "fitting_low": fitting[:, k].min(), "fitting_high": fitting[:, k].max()})
            pd.DataFrame(rounds).to_csv(folder / "rounds.csv", index=False, float_format=core.FULL_PRECISION)
            pd.DataFrame(face_rows).to_csv(folder / "faces.csv", index=False, float_format=core.FULL_PRECISION)
            pd.DataFrame(bound_rows).to_csv(folder / "bounds.csv", index=False, float_format=core.FULL_PRECISION)
            np.savez_compressed(folder / "samples.npz", point=samples, miss=misses, held_back=held_back)
            np.savez_compressed(folder / "fitting.npz", point=fitting, source=sources)
            print(pd.DataFrame(rounds).iloc[-1].to_string() + "\n", flush=True)
            if not failed:
                write_outer_bounds(problem, c, b, A, wider, middle, half, fitting, folder)
                break
            grew = np.any(grown_low != low) or np.any(grown_high != high)
            if grew:
                slab = 1 - np.prod((high - low) / (grown_high - grown_low))
                count = int(np.ceil(total * slab))
                if simulations + count * m > BUDGET:
                    print(f"round {round_number}: the budget of {BUDGET} simulations stops the growth", flush=True)
                    break
                print(f"{name}, round {round_number}: the box grows; {count} new samples in the new part",
                      flush=True)
                new = uniform_outside(rng, grown_low, grown_high, low, high, count)
                samples = np.vstack([samples, new])
                misses = np.vstack([misses, pr.misses(pool, problem, new)])
                held_back = np.concatenate([held_back, np.arange(count) % HELD_BACK_EVERY == 0])
                simulations += count * m
                low, high = grown_low, grown_high
                low_inside, high_inside = low > problem.low, high < problem.high
            failed_now = {(f["k"], f["side"]) for f in failed}
            stall = stall + 1 if (not grew and failed_now == last_failed) else 0
            last_failed = failed_now
            if stall >= STALL_ROUNDS - 1:
                print(f"The test stops: the same faces failed in {STALL_ROUNDS} rounds with no growth.", flush=True)
                break


def write_outer_bounds(problem, c, b, A, wider, middle, half, fitting, folder):
    """Write the outer bounds of each parameter (item 5) with the guard of step 10."""
    n, rows = len(middle), []
    for k in range(n):
        bounds = {}
        for side, sign in SIDES:
            program, w = relaxation_with_products(c, b, A, wider, -sign * np.eye(n)[k])
            program.solve(solver=cp.CLARABEL)
            bounds[side] = middle[k] + half[k] * w.value[k] if program.status in proven_range.FEASIBLE else np.nan
        tolerance = proven_range.BOUND_TOLERANCE * half[k]
        rows.append({"parameter_row": problem.rows[k], "outer_low": bounds["low"], "outer_high": bounds["high"],
                     "fitting_low": fitting[:, k].min(), "fitting_high": fitting[:, k].max(),
                     "excludes_fitting": bool(bounds["low"] > fitting[:, k].min() + tolerance or
                                              bounds["high"] < fitting[:, k].max() - tolerance)})
    table = pd.DataFrame(rows)
    table.to_csv(folder / "outer_bounds.csv", index=False, float_format=core.FULL_PRECISION)
    print(table.to_string(), flush=True)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "GRI-Mech 3.0")
