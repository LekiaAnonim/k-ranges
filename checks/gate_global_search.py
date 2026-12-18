"""Gate test 4 of the refine loop (PLAN.md, "Gate test 4: a global search of the allowed box"): a search of all of the
allowed box that removes each piece where no point of F can be.

F is the set of points of the active parameters where the group of the mechanism fits: |miss_i| <= u_i for every
measurement i, in direct simulation. Gate test 3 (checks/gate_cut_boxes.py) looks only near the known fitting points,
thus it can prove a range only for the part of F that contains these points. This test looks at all of the allowed
box. The pieces that it does not remove contain all of F, if epsilon is a bound of the error of the quadratics. Thus
the range of these pieces is a proven range at the end of each round.
  1. The start. The pieces of a run of gate test 3 (START_FOLDER) fill its outer box. The rest of the allowed box is
     slabs: the boxes of gate_cut_boxes.new_part_boxes from the outer box to the allowed box. In this test, the
     pieces of the outer box stay, and they give their box limits. The test does not fit them.
  2. The measurements of a slab. A slab gets PILOT_SAMPLES uniform samples with all measurements. For each
     measurement, the smallest |miss| / u at these samples shows how well the measurement can remove the slab. The
     FIRST_MEASUREMENTS measurements with the largest value are the set of the slab. A relaxation with fewer
     measurements has more solutions, thus a removal with the set is also a removal with all measurements.
  3. The removal test. Uniform samples fill the piece to TOTAL samples with a miss of each measurement of the set.
     The quadratics and epsilon (the largest held-back error) are those of gate test 3. When the relaxation of the
     piece with u + epsilon and the RLT conditions has no solution, the test removes the piece.
  4. A piece that stays. A local search on the quadratics (SLSQP) finds the point of the piece with the smallest
     largest |q_i| / u_i. Direct simulation with all measurements tests this point. When the group fits, the point is a
     new fitting point. When it does not fit, the point becomes a sample, and the ADDED_MEASUREMENTS measurements with
     the largest |miss| / u at the point that are not in the set join the set. The samples of the piece get their
     misses. Then the piece is cut into two halves. The cut goes along the parameter where the relaxed bound of the
     piece is farthest outside the range of the fitting points, over the allowed width. When no relaxed bound is
     outside this range, the cut goes along the parameter where the piece is widest over the allowed width.
  5. The halves of a cut. A half keeps the quadratics of the piece (gate_cut_boxes.quadratics_on_part). The
     measurements with epsilon / u above REFIT_ABOVE and the new measurements of the set get new quadratics in the
     half, from samples of only these measurements. For a measurement that had a quadratic, the half keeps the
     quadratic with the smaller epsilon.
  6. The proven range at the end of each round. For each parameter, it goes from the lowest to the highest relaxed
     bound of the pieces that stay. A piece of the outer box gives its box limits.
  7. The test stops after MOST_ROUNDS rounds, at BUDGET simulations, at MOST_PIECES pieces, when no piece is left to
     test, or when a removed piece contains a fitting point (then epsilon is not a bound).

The known fitting points are those of the run of gate test 3. Each of them must be in a piece that stays.

This check writes into <out>/gate_global_search/<mechanism file stem>/: rounds.csv (one row per round), pieces.csv
(one row per round and tested piece), ranges.csv (one row per round and parameter), samples.npz (the samples of the
slabs: points, misses with NaN for the measurements that a sample does not have, held-back flags) and fitting.npz.
run (from k_ranges): K_RANGES_JOB=JOB_FILE python -m checks.gate_global_search [MECHANISM]
"""
import sys
import time
from dataclasses import dataclass

import cvxpy as cp
import numpy as np
import pandas as pd
from scipy.optimize import minimize

from checks import gate_cut_boxes as third_gate
from checks import gate_growing_box as second_gate
from minimal import core
from minimal import fit_test
from minimal import job
from minimal import problem as pr
from minimal import proven_range
from minimal import walk_to_corners

START_FOLDER = "gate_cut_boxes_new_part"
FOLDER = "gate_global_search"
PILOT_SAMPLES = 20
FIRST_MEASUREMENTS = 40
ADDED_MEASUREMENTS = 20
REFIT_ABOVE = 0.2
SAMPLES_PER_TERM = 3
HELD_BACK_EVERY = 5
MOST_ROUNDS = 3
BUDGET = 3_000_000
MOST_PIECES = 200
SEED = 20261213
RETRY_ITERATIONS = 2000
BOX_TOLERANCE = 1e-9                              # a fitting point this near the outer box (over its width) is inside
PASSED = third_gate.PASSED


@dataclass(eq=False)
class SearchPiece:
    """One box of the allowed box. A slab and its halves have a set of measurements and quadratics for this set."""
    number: int
    parent: int
    made_in_round: int
    low: np.ndarray
    high: np.ndarray
    in_outer_box: bool = False                    # a piece of the run of gate test 3: it stays, with its box limits
    measured: np.ndarray = None                   # the indices of the measurements of the set, in increasing order
    quadratics: tuple = None                      # c, b, A, epsilon of the measurements of the set
    kept: tuple = None                            # after a cut: c, b, A, epsilon of the piece, for this half
    kept_measured: np.ndarray = None              # after a cut: the measurements of kept
    added: np.ndarray = None                      # the measurements that join the set at the next cut
    removed: bool = False

    @property
    def middle(self):
        return (self.low + self.high) / 2

    @property
    def half(self):
        return (self.high - self.low) / 2


def simulated(pool, problem, points, columns):
    """Return the misses of the measurements `columns` (indices) at the points, in a full-width array with NaN for
    the other measurements. A miss that is not finite (a delay of 0, or a failed simulation) is NaN."""
    full = np.full((len(points), len(problem.u)), np.nan)
    if len(points) and len(columns):
        part = pr.misses(pool, pr.with_measurements(problem, problem.measurements.index[columns]), points)
        full[:, columns] = np.where(np.isfinite(part), part, np.nan)
    return full


def first_set(pilot_misses, u, count):
    """Return the measurements of a slab (item 2): the count measurements with the largest smallest |miss| / u at the
    pilot samples. A measurement with no finite miss at the pilot samples is not in the set."""
    relative = np.abs(pilot_misses) / u
    with np.errstate(all="ignore"):
        score = np.where(np.all(np.isnan(relative), axis=0), -np.inf, np.nanmin(relative, axis=0))
    return np.sort(np.argsort(-score, kind="stable")[:count])


def best_point_in_piece(c, b, A, u, start):
    """Return the point of the piece with the smallest largest |q_i| / u_i that a local search (SLSQP) finds from
    start, and this value."""
    n = len(start)

    def slopes(x):
        return b + 2 * np.einsum("ijk,k->ij", A, x[:-1])

    constraints = [{"type": "ineq", "fun": lambda x: x[-1] * u - second_gate.quadratic_values(c, b, A, x[:-1]),
                    "jac": lambda x: np.hstack([-slopes(x), u[:, None]])},
                   {"type": "ineq", "fun": lambda x: x[-1] * u + second_gate.quadratic_values(c, b, A, x[:-1]),
                    "jac": lambda x: np.hstack([slopes(x), u[:, None]])}]
    first = np.clip(start, -1.0, 1.0)
    x0 = np.append(first, np.max(np.abs(second_gate.quadratic_values(c, b, A, first)) / u))
    result = minimize(lambda x: x[-1], x0, jac=lambda x: np.eye(n + 1)[-1], bounds=[(-1.0, 1.0)] * n + [(0.0, None)],
                      constraints=constraints, method="SLSQP", options={"maxiter": 500})
    best = np.clip(result.x[:-1], -1.0, 1.0)
    return best, float(np.max(np.abs(second_gate.quadratic_values(c, b, A, best)) / u))


def solved_status(program):
    """Solve a relaxation with Clarabel and return its status. When the solver stops at its iteration limit, or
    fails, it tries again with RETRY_ITERATIONS iterations. A panic of the Clarabel library (a BaseException) is a
    failure of the solver."""
    for options in ({}, {"max_iter": RETRY_ITERATIONS}):
        try:
            program.solve(solver=cp.CLARABEL, **options)
        except (KeyboardInterrupt, SystemExit):
            raise
        except BaseException:
            status = "solver error"
        else:
            status = program.status
        if status in PASSED or status in proven_range.FEASIBLE:
            break
    return status


def removal_test(piece, u):
    """Return the status of the relaxation of the piece with u + epsilon and the RLT conditions (item 3), and its point
    w (None without one)."""
    c, b, A, epsilon = piece.quadratics
    program, w = second_gate.relaxation_with_products(c, b, A, u[piece.measured] + epsilon, np.zeros(len(piece.low)))
    status = solved_status(program)
    return status, (None if status not in proven_range.FEASIBLE or w.value is None else np.clip(w.value, -1.0, 1.0))


def to_refit(piece, u):
    """Return the measurements of the set of a piece that get new quadratics in this round: all of the set for a slab;
    for a half, the measurements with epsilon / u above REFIT_ABOVE in the piece and the new measurements of the set."""
    if piece.kept is None:
        return piece.measured
    large = piece.kept_measured[piece.kept[3] / u[piece.kept_measured] > REFIT_ABOVE]
    return np.union1d(large, np.setdiff1d(piece.measured, piece.kept_measured))


def fill_count(piece, samples, misses, columns, total):
    """Return the number of new samples that the piece needs: total samples with a miss of each measurement of
    columns."""
    have = np.sum(third_gate.inside(samples, piece.low, piece.high) & np.all(np.isfinite(misses[:, columns]), axis=1))
    return max(total - int(have), 0)


def fitted(piece, samples, misses, held_back, u):
    """Return the set and the quadratics of the set of the piece (item 3 for a slab, item 5 for a half). A measurement
    that has fewer usable fit samples than terms of the quadratic, or no usable held-back sample, does not get a new
    quadratic. When it has no quadratic of the piece either, it leaves the set. A set with fewer measurements removes
    fewer pieces, but each removal stays valid."""
    mask = third_gate.inside(samples, piece.low, piece.high)
    w = (samples[mask] - piece.middle) / piece.half
    terms = (len(piece.low) + 1) * (len(piece.low) + 2) // 2
    usable = np.isfinite(misses[mask])
    enough = (np.sum(usable & ~held_back[mask, None], axis=0) >= terms) & (np.sum(usable & held_back[mask, None], axis=0) >= 1)
    refit = to_refit(piece, u)
    refit = refit[enough[refit]]
    old = {} if piece.kept is None else {row: i for i, row in enumerate(piece.kept_measured)}
    measured = np.array([row for row in piece.measured if row in old or enough[row]], dtype=int)
    new_c, new_b, new_A, new_epsilon = proven_range.fitted_quadratics(w, misses[mask][:, refit], held_back[mask])
    if piece.kept is None:
        return refit, (new_c, new_b, new_A, new_epsilon)
    n, count = len(piece.low), len(measured)
    c, b, A, epsilon = np.zeros(count), np.zeros((count, n)), np.zeros((count, n, n)), np.full(count, np.inf)
    for j, row in enumerate(measured):
        if row in old:
            i = old[row]
            c[j], b[j], A[j], epsilon[j] = piece.kept[0][i], piece.kept[1][i], piece.kept[2][i], piece.kept[3][i]
    for i, row in enumerate(refit):
        j = int(np.searchsorted(measured, row))
        if new_epsilon[i] < epsilon[j]:
            c[j], b[j], A[j], epsilon[j] = new_c[i], new_b[i], new_A[i], new_epsilon[i]
    assert np.all(np.isfinite(epsilon)), "a measurement of the set has no quadratic"
    return measured, (c, b, A, epsilon)


def relaxed_bounds(piece, u):
    """Return the lowest and the highest value of each parameter that the relaxation of the piece allows, and the
    statuses of the relaxations. When a relaxation has no usable solution, the bound is the limit of the piece."""
    c, b, A, epsilon = piece.quadratics
    wider = u[piece.measured] + epsilon
    bounds, statuses = {-1.0: piece.low.copy(), 1.0: piece.high.copy()}, []
    for k in range(len(piece.low)):
        for sign in (-1.0, 1.0):
            program, w = second_gate.relaxation_with_products(c, b, A, wider, -sign * np.eye(len(piece.low))[k])
            status = solved_status(program)
            statuses.append(status)
            if status in proven_range.FEASIBLE and w.value is not None:
                bounds[sign][k] = piece.middle[k] + piece.half[k] * float(np.clip(w.value[k], -1.0, 1.0))
    return bounds[-1.0], bounds[1.0], statuses


def cut_parameter(piece, bound_low, bound_high, fitting, width):
    """Return the parameter of the cut of a piece that stays (item 4)."""
    outside = np.maximum(np.maximum(fitting.min(axis=0) - bound_low, bound_high - fitting.max(axis=0)), 0.0) / width
    if np.any(outside > 0):
        return int(np.argmax(outside))
    return int(np.argmax((piece.high - piece.low) / width))


def main(name):
    out = job.OUT
    rng = np.random.default_rng(SEED)
    problem, _ = walk_to_corners.group_problem(name, out)
    start = out / START_FOLDER / problem.stem
    folder = out / FOLDER / problem.stem
    folder.mkdir(parents=True, exist_ok=True)
    n, m, u = len(problem.rows), len(problem.u), problem.u
    total = int(np.ceil(SAMPLES_PER_TERM * (n + 1) * (n + 2) // 2 * HELD_BACK_EVERY / (HELD_BACK_EVERY - 1)))
    allowed_volume = np.prod(problem.high - problem.low)
    started_pieces = np.load(start / "pieces.npz")
    outer_low, outer_high = started_pieces["low"].min(axis=0), started_pieces["high"].max(axis=0)
    pieces = [SearchPiece(int(number), -1, 0, low, high, in_outer_box=True)
              for number, low, high in zip(started_pieces["number"], started_pieces["low"], started_pieces["high"])]
    next_number = int(started_pieces["number"].max()) + 1
    for low, high in third_gate.new_part_boxes(outer_low, outer_high, problem.low, problem.high):
        pieces.append(SearchPiece(next_number, -1, 0, low, high))
        next_number += 1
    fitting = np.load(start / "fitting.npz")
    fitting, sources = fitting["point"], fitting["source"]
    print(f"{name}: {sum(p.in_outer_box for p in pieces)} pieces in the outer box "
          f"({np.prod(outer_high - outer_low) / allowed_volume:.2e} of the allowed volume), "
          f"{sum(not p.in_outer_box for p in pieces)} slabs, {len(fitting)} fitting points", flush=True)
    samples, misses, held_back = np.empty((0, n)), np.empty((0, m)), np.empty(0, dtype=bool)
    simulations, rounds, piece_rows, range_rows, stop = 0, [], [], [], None

    def add_samples(points, new_misses, back):
        nonlocal samples, misses, held_back
        samples, misses = np.vstack([samples, points]), np.vstack([misses, new_misses])
        held_back = np.concatenate([held_back, back])

    with fit_test.simulation_pool() as pool:
        for round_number in range(MOST_ROUNDS):
            started = time.perf_counter()
            to_test = [p for p in pieces if not p.removed and not p.in_outer_box and p.quadratics is None]
            if not to_test:
                stop = "no piece to test"
                break
            # item 2: the pilot samples and the set of each new slab
            slabs = [p for p in to_test if p.measured is None]
            if simulations + len(slabs) * PILOT_SAMPLES * m > BUDGET:
                stop = f"the budget of {BUDGET} simulations"
                break
            new_fitting = 0
            for p in slabs:
                pilot = p.low + (p.high - p.low) * rng.random((PILOT_SAMPLES, n))
                pilot_misses = simulated(pool, problem, pilot, np.arange(m))
                simulations += PILOT_SAMPLES * m
                add_samples(pilot, pilot_misses, np.arange(PILOT_SAMPLES) % HELD_BACK_EVERY == 0)
                for point, miss in zip(pilot, pilot_misses):
                    if np.all(pr.fits(miss[None, :], problem)):
                        fitting, sources = np.vstack([fitting, point]), np.append(sources, f"pilot round {round_number}")
                        new_fitting += 1
                p.measured = first_set(pilot_misses, u, FIRST_MEASUREMENTS)
            # item 3: the fill
            plans = [(p, to_refit(p, u)) for p in to_test]
            counts = [fill_count(p, samples, misses, columns, total) for p, columns in plans]
            cost = sum(count * len(columns) for count, (_, columns) in zip(counts, plans))
            if simulations + cost > BUDGET:
                stop = f"the budget of {BUDGET} simulations"
                break
            print(f"{name}, round {round_number}: {len(to_test)} pieces ({len(slabs)} new slabs), {sum(counts)} new "
                  f"samples, {cost} simulations", flush=True)
            fills = []
            for (p, columns), count in zip(plans, counts):
                points = p.low + (p.high - p.low) * rng.random((count, n))
                fills.append((points, simulated(pool, problem, points, columns), np.arange(count) % HELD_BACK_EVERY == 0))
            if fills:
                add_samples(*(np.concatenate(parts) for parts in zip(*fills)))
            simulations += cost
            # item 3: the fit and the removal test
            staying = []
            for p in to_test:
                p.measured, p.quadratics = fitted(p, samples, misses, held_back, u)
                p.kept = p.kept_measured = None
                status, w = removal_test(p, u)
                p.removed = status in PASSED
                ratio = p.quadratics[3] / u[p.measured]
                row = {"round": round_number, "piece": p.number, "parent": p.parent, "made_in_round": p.made_in_round,
                       "volume_over_allowed": float(np.prod(p.high - p.low) / allowed_volume),
                       "measurements": len(p.measured),
                       "samples": int(np.sum(third_gate.inside(samples, p.low, p.high))),
                       "epsilon_over_u_median": float(np.median(ratio)), "epsilon_over_u_largest": float(ratio.max()),
                       "relaxation": status, "removed": p.removed}
                piece_rows.append(row)
                if not p.removed:
                    staying.append((p, w, row))
            # item 4: the best point of each piece that stays, with all measurements
            best = [best_point_in_piece(*p.quadratics[:3], u[p.measured], np.zeros(n) if w is None else w)
                    for p, w, _ in staying]
            best_points = np.array([p.middle + p.half * point for (p, _, _), (point, _) in zip(staying, best)]).reshape(-1, n)
            best_misses = simulated(pool, problem, best_points, np.arange(m))
            simulations += len(best_points) * m
            for (p, _, row), (_, value), point, miss in zip(staying, best, best_points, best_misses):
                relative = np.abs(miss) / u
                fits = bool(np.all(pr.fits(miss[None, :], problem)))
                row.update({"best_point_largest_quadratic_in_u": value,
                            "best_point_largest_miss_in_u": float(np.nanmax(relative)) if np.any(np.isfinite(relative))
                            else np.nan, "best_point_fits": fits})
                if fits:
                    fitting, sources = np.vstack([fitting, point]), np.append(sources, f"best point round {round_number}")
                    new_fitting += 1
                else:
                    add_samples(point[None, :], miss[None, :], np.array([False]))
                    candidates = np.setdiff1d(np.flatnonzero(np.isfinite(relative)), p.measured)
                    added = candidates[np.argsort(-relative[candidates], kind="stable")[:ADDED_MEASUREMENTS]]
                    inside_piece = np.flatnonzero(third_gate.inside(samples, p.low, p.high))
                    need = inside_piece[~np.all(np.isfinite(misses[inside_piece][:, added]), axis=1)]
                    if len(added) and len(need):
                        part = simulated(pool, problem, samples[need], added)
                        misses[np.ix_(need, added)] = part[:, added]
                        simulations += len(need) * len(added)
                    p.added = added
                    row["measurements_added"] = len(added)
            # item 6: the proven range, and item 4: the cuts
            proven_low, proven_high = outer_low.copy(), outer_high.copy()
            for p, _, row in staying:
                low_k, high_k, statuses = relaxed_bounds(p, u)
                row["bounds_from_piece_limits"] = sum(s not in proven_range.FEASIBLE for s in statuses)
                row["bounds_inaccurate"] = sum(s == "optimal_inaccurate" for s in statuses)
                proven_low, proven_high = np.minimum(proven_low, low_k), np.maximum(proven_high, high_k)
                k = cut_parameter(p, low_k, high_k, fitting, problem.width)
                row["cut_parameter_row"] = problem.rows[k]
                cut = (p.low[k] + p.high[k]) / 2
                pieces.remove(p)
                new_set = p.measured if p.added is None else np.union1d(p.measured, p.added)
                for part_low, part_high in ((p.low, np.where(np.arange(n) == k, cut, p.high)),
                                            (np.where(np.arange(n) == k, cut, p.low), p.high)):
                    half = SearchPiece(next_number, p.number, round_number + 1, part_low.copy(), part_high.copy(),
                                       measured=new_set.copy())
                    half.kept = third_gate.quadratics_on_part(p.quadratics, p.low, p.high, part_low, part_high)
                    half.kept_measured = p.measured.copy()
                    pieces.append(half)
                    next_number += 1
            removed_pieces = [p for p in pieces if p.removed]
            in_removed = sum(int(np.any(third_gate.inside(fitting, p.low, p.high))) for p in removed_pieces)
            removed_volume = sum(np.prod(p.high - p.low) for p in removed_pieces) / allowed_volume
            slack = BOX_TOLERANCE * (outer_high - outer_low)
            outside_outer = int(np.sum(~third_gate.inside(fitting, outer_low - slack, outer_high + slack)))
            rounds.append({"mechanism": name, "round": round_number, "pieces_tested": len(to_test),
                           "new_slabs": len(slabs), "removed_now": len(to_test) - len(staying),
                           "staying": len(staying), "removed_total": len(removed_pieces),
                           "removed_volume_over_allowed": removed_volume, "pieces": len(pieces),
                           "new_fitting_points": new_fitting, "fitting_points_outside_outer_box": outside_outer,
                           "removed_pieces_with_fitting_points": in_removed,
                           "relaxation_solver_errors": sum(row["relaxation"] == "solver error" for _, _, row in staying),
                           "bounds_from_piece_limits": sum(row.get("bounds_from_piece_limits", 0)
                                                           for _, _, row in staying),
                           "simulations_so_far": simulations,
                           "seconds": time.perf_counter() - started})
            verified_low, verified_high = fitting.min(axis=0), fitting.max(axis=0)
            for k in range(n):
                range_rows.append({"round": round_number, "parameter_row": problem.rows[k],
                                   "proven_low": proven_low[k], "proven_high": proven_high[k],
                                   "proven_over_allowed": (proven_high[k] - proven_low[k]) / problem.width[k],
                                   "proven_over_verified": (proven_high[k] - proven_low[k])
                                   / (verified_high[k] - verified_low[k]),
                                   "fitting_low": verified_low[k], "fitting_high": verified_high[k],
                                   "outer_box_low": outer_low[k], "outer_box_high": outer_high[k]})
            for table, rows in (("rounds", rounds), ("pieces", piece_rows), ("ranges", range_rows)):
                pd.DataFrame(rows).to_csv(folder / f"{table}.csv", index=False, float_format=core.FULL_PRECISION)
            np.savez_compressed(folder / "samples.npz", point=samples, miss=misses, held_back=held_back)
            np.savez_compressed(folder / "fitting.npz", point=fitting, source=sources)
            print(pd.DataFrame(rounds).iloc[-1].to_string(), flush=True)
            this_round = pd.DataFrame(range_rows)
            print(this_round[this_round["round"] == round_number][
                ["parameter_row", "proven_over_allowed", "proven_over_verified"]].round(3).T.to_string() + "\n",
                flush=True)
            if in_removed:
                stop = "a removed piece contains a fitting point: epsilon is not a bound"
                break
            if len(pieces) > MOST_PIECES:
                stop = f"more than {MOST_PIECES} pieces"
                break
        else:
            stop = f"{MOST_ROUNDS} rounds"
    print(f"The test stops: {stop}.", flush=True)


if __name__ == "__main__":
    try:
        main(sys.argv[1] if len(sys.argv) > 1 else "GRI-Mech 3.0")
    finally:
        fit_test.close_pool()
