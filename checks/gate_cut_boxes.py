"""Gate test 3 of the refine loop (PLAN.md, "Steps 8 to 10 as one refine loop"): a box that grows where F reaches
its faces, and that is cut into pieces where the quadratics are too coarse to prove that F does not reach a face.

F is the set of points of the active parameters where the group of the mechanism fits: |miss_i| <= u_i for every
measurement i, in direct simulation. The test looks for an outer box with this property: no point of F is on a face
of the box that is inside the allowed box. Then the part of F that contains the known fitting points is inside the
outer box, and the outer box gives a proven range of each parameter (proven under the assumption that epsilon is a
bound of the error of the quadratics).

The outer box is a union of pieces. Each piece is a box with its own samples, its own quadratics and its own epsilon.
A point of a piece has the coordinates w in [-1, 1]^n, with p = middle + half_width w.
  1. The fitting points are those of gate test 2 (gate_growing_box/fitting.npz): the start point of step 8, the
     verified end points of step 9 and the face points of step 10 that fit. Each must fit again in direct
     simulation, within SIMULATION_NOISE. The first outer box is the smallest box that contains them, made
     REGION_FACTOR times wider about its middle and cut to the allowed box. It is the first piece.
  2. A piece gets samples and quadratics only when it has a face to test. Uniform new samples fill the piece to
     3 x T(n) samples for the fit and one held-back sample in HELD_BACK_EVERY. The samples of the earlier tests stay
     where they are inside the piece. The quadratics, epsilon and the relaxation with the RLT conditions are those of
     gate test 2 (checks/gate_growing_box.py). A piece keeps its quadratics: a new sample changes only the
     quadratics of the pieces that are made after it.
  3. A face of a piece is open when it is on a face of the outer box that is inside the allowed box, and when the
     relaxation of this piece has not excluded it yet. For each open face (w_k = -1 or w_k = 1), the relaxation of
     the piece with u + epsilon has no solution, or it has one. No solution: the face of the piece passes. A part of a
     face that passed stays passed, also in the halves of a cut piece, because the quadratics of the larger piece
     prove it.
  4. For each face that fails, a local search on the quadratics (SLSQP) starts at the point of the relaxation. It
     finds the point of the face with the smallest largest |q_i| / u_i. The search uses u, not u + epsilon, thus it
     looks for a point of F and not for a point that only the wide bands accept. Direct simulation of the group at
     this point gives one of two results:
       - the group fits: the point is a new fitting point. F reaches this face, and the outer box grows on this side
         by GROWTH x its width. The grown outer box becomes one piece (the earlier pieces and their cuts end), and
         only its new part gets new samples: total x (new volume / volume of the grown box), as many as a uniform
         fill puts there. A new piece for each new part would need total samples for each grown side.
       - the group does not fit: the point becomes a sample, and the piece is cut into two halves. The cut goes along
         the parameter with the largest effect on the measurement with the largest miss at the point: the largest
         |b_ij| + |A_ijj| + sum over k != j of |A_ijk + A_ikj|, the change of its quadratic along w_j. When a piece
         has more than one such face, the effects of the faces are added.
  5. The test stops when no open face is left, after MOST_ROUNDS rounds, at BUDGET simulations, or at MOST_PIECES
     pieces. When no open face is left, the outer box is the proven range. The relaxation of each piece can make
     each bound narrower: the bound of a parameter is the most extreme bound of the relaxations of the pieces (a
     piece without quadratics gives its own limits). The guard of step 10 compares these bounds with the fitting
     points.

The fitting points are not samples of a fit. Thus they test epsilon: a fitting point where a quadratic of its piece
is outside u + epsilon + SIMULATION_NOISE u shows that the quadratics can exclude a point of F. The test reports
these points in each round.

This check writes into <out>/gate_cut_boxes/<mechanism file stem>/: rounds.csv (one row per round), faces.csv (one row per round and failed
face), pieces.csv and pieces.npz (the pieces at the end of each round), bounds.csv (the outer box, and at the end the
bounds of the relaxations), samples.npz and fitting.npz. A new run starts from samples.npz of an earlier run, thus it
does not simulate the same samples again.
run (from k_ranges): K_RANGES_JOB=JOB_FILE python -m checks.gate_cut_boxes [MECHANISM]
on the cluster: sbatch checks/gate_cut_boxes_mpi.slurm [MECHANISM]
"""
import sys
import time
from dataclasses import dataclass, field

import cvxpy as cp
import numpy as np
import pandas as pd

from checks import gate_bound_tightening as first_gate
from checks import gate_growing_box as second_gate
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
MOST_ROUNDS = 30
MOST_PIECES = 64
BUDGET = 6_000_000
SEED = 20261212
FOLDER = "gate_cut_boxes"
SIDES = second_gate.SIDES
SIMULATION_NOISE = second_gate.SIMULATION_NOISE
PASSED = ("infeasible", "infeasible_inaccurate")


@dataclass(eq=False)
class Piece:
    """One box of the outer box, with its quadratics (None until the piece has a face to test)."""
    number: int
    parent: int
    made_in_round: int
    low: np.ndarray
    high: np.ndarray
    passed: set = field(default_factory=set)       # the faces (k, side) of the outer box that this piece excludes
    quadratics: tuple = None                       # c, b, A, epsilon
    cut_row: int = -1                              # the parameter row of the cut that made the two halves
    old_box: tuple = None                          # after a growth: the outer box before it (low, high)

    @property
    def middle(self):
        return (self.low + self.high) / 2

    @property
    def half(self):
        return (self.high - self.low) / 2


def inside(points, low, high):
    """Return True for each point inside the box [low, high]."""
    return np.all((points >= low) & (points <= high), axis=1)


def open_faces(piece, low, high, low_inside, high_inside):
    """Return the faces (k, side, sign) of the piece that are on a face of the outer box inside the allowed box, and
    that the piece has not excluded."""
    faces = []
    for k in range(len(low)):
        if low_inside[k] and piece.low[k] == low[k] and (k, "low") not in piece.passed:
            faces.append((k, "low", -1.0))
        if high_inside[k] and piece.high[k] == high[k] and (k, "high") not in piece.passed:
            faces.append((k, "high", 1.0))
    return faces


def change_along(b, A, i):
    """Return the change of the quadratic of measurement i along each w_j (item 4)."""
    off = np.abs(A[i] + A[i].T)
    np.fill_diagonal(off, 0.0)
    return np.abs(b[i]) + np.abs(np.diag(A[i])) + off.sum(axis=1)


def same_problem(data, problem, key):
    """Return True when the points of a saved file have the parameters and the measurements of the problem. The
    files of gate test 2 are for one mechanism only."""
    return data["point"].shape[1] == len(problem.rows) and (key != "miss" or data[key].shape[1] == len(problem.u))


def new_sample_count(piece, samples, total):
    """Return the number of new samples of a piece (item 2). After a growth, the new part of the piece gets
    total x (volume of the new part / volume of the piece) samples: as many as a uniform fill of the piece puts there.
    Else the piece gets the samples that it needs to have total samples."""
    if piece.old_box is not None:
        old_low, old_high = piece.old_box
        return int(np.ceil(total * (1 - np.prod((old_high - old_low) / (piece.high - piece.low)))))
    return max(total - int(inside(samples, piece.low, piece.high).sum()), 0)


def new_samples(rng, piece, count):
    """Return count uniform samples of the piece; after a growth, only in the new part of the piece."""
    if piece.old_box is not None:
        return second_gate.uniform_outside(rng, piece.low, piece.high, *piece.old_box, count)
    return piece.low + (piece.high - piece.low) * rng.random((count, len(piece.low)))


def starting_samples(problem, out, folder):
    """Return the samples of the earlier runs of this test, else those of gate test 2, else those of the step 10
    region and of the first gate test: points, misses, held-back flags."""
    for saved in (folder / "samples.npz", out / "gate_growing_box" / "samples.npz"):
        if saved.exists() and same_problem(np.load(saved), problem, "miss"):
            data = np.load(saved)
            print(f"samples from {saved}: {len(data['point'])}", flush=True)
            return data["point"], data["miss"], data["held_back"].astype(bool)
    return second_gate.earlier_samples(problem, out)


def starting_fitting_points(pool, problem, out):
    """Return the known fitting points of gate test 2, or the known fitting points of the first gate test when gate
    test 2 has no file for this problem."""
    saved = out / "gate_growing_box" / "fitting.npz"
    if saved.exists() and same_problem(np.load(saved), problem, "point"):
        data = np.load(saved)
        return data["point"], data["source"]
    return first_gate.known_fitting_points(pool, problem, out)


def face_test(piece, k, sign, wider):
    """Return the status of the relaxation of the piece on the face w_k = sign, and its point w (None without one)."""
    c, b, A, _ = piece.quadratics
    program, w = second_gate.relaxation_with_products(c, b, A, wider, np.zeros(len(piece.low)),
                                                      [lambda v, k=k, s=sign: v[k] == s])
    try:
        program.solve(solver=cp.CLARABEL)
    except cp.SolverError:
        return "solver error", None
    return program.status, (None if w.value is None else np.clip(w.value, -1.0, 1.0))


def relaxed_bound(piece, k, sign, wider):
    """Return the lowest (sign -1) or highest (sign 1) value of parameter k that the relaxation of the piece allows,
    None when the relaxation has no solution, or the limit of the piece when the solver fails."""
    c, b, A, _ = piece.quadratics
    program, w = second_gate.relaxation_with_products(c, b, A, wider, -sign * np.eye(len(piece.low))[k])
    try:
        program.solve(solver=cp.CLARABEL)
    except cp.SolverError:
        return piece.high[k] if sign > 0 else piece.low[k]
    if program.status in PASSED:
        return None
    if program.status not in proven_range.FEASIBLE:
        return piece.high[k] if sign > 0 else piece.low[k]
    return piece.middle[k] + piece.half[k] * w.value[k]


def main(name):
    out = job.OUT
    rng = np.random.default_rng(SEED)
    problem, _ = walk_to_corners.group_problem(name, out)
    folder = out / FOLDER / problem.stem
    folder.mkdir(parents=True, exist_ok=True)
    n, m = len(problem.rows), len(problem.u)
    total = int(np.ceil(SAMPLES_PER_TERM * (n + 1) * (n + 2) // 2 * HELD_BACK_EVERY / (HELD_BACK_EVERY - 1)))
    samples, misses, held_back = starting_samples(problem, out, folder)
    rounds, face_rows, piece_rows, bound_rows, simulations = [], [], [], [], 0
    with fit_test.simulation_pool() as pool:
        fitting, sources = starting_fitting_points(pool, problem, out)
        fitting_miss = pr.misses(pool, problem, fitting)
        simulations += len(fitting) * m
        largest = np.nanmax(np.abs(fitting_miss) / problem.u, axis=1)
        print(f"{name}: {len(fitting)} known fitting points simulated again: {int(np.sum(largest <= 1))} fit, "
              f"{int(np.sum((largest > 1) & (largest <= 1 + SIMULATION_NOISE)))} fit within the noise "
              f"(largest miss {largest.max():.6f} u)", flush=True)
        assert np.all(largest <= 1 + SIMULATION_NOISE), "a known fitting point does not fit in direct simulation"
        middle = (fitting.min(axis=0) + fitting.max(axis=0)) / 2
        half = REGION_FACTOR * (fitting.max(axis=0) - fitting.min(axis=0)) / 2
        low = np.where(middle - half > problem.low, middle - half, problem.low)
        high = np.where(middle + half < problem.high, middle + half, problem.high)
        pieces = [Piece(0, -1, 0, low.copy(), high.copy())]
        next_number, stop = 1, None
        for round_number in range(MOST_ROUNDS):
            started = time.perf_counter()
            low_inside, high_inside = low > problem.low, high < problem.high
            to_test = [p for p in pieces if open_faces(p, low, high, low_inside, high_inside)]
            if not to_test:
                stop = "no open face"
                break
            # item 2: fill and fit the pieces with a face to test, with one batch of simulations
            filling = [p for p in to_test if p.quadratics is None]
            counts = [new_sample_count(p, samples, total) for p in filling]
            if simulations + sum(counts) * m > BUDGET:
                stop = f"the budget of {BUDGET} simulations"
                break
            if sum(counts):
                print(f"{name}, round {round_number}: {sum(counts)} new samples in {len(filling)} pieces x {m} "
                      f"measurements", flush=True)
                new = np.vstack([new_samples(rng, p, count) for p, count in zip(filling, counts)])
                samples = np.vstack([samples, new])
                misses = np.vstack([misses, pr.misses(pool, problem, new)])
                held_back = np.concatenate([held_back, np.concatenate([np.arange(count) % HELD_BACK_EVERY == 0
                                                                       for count in counts])])
                simulations += sum(counts) * m
                np.savez_compressed(folder / "samples.npz", point=samples, miss=misses, held_back=held_back)
            excluded = 0
            for p in filling:
                mask = inside(samples, p.low, p.high)
                p.quadratics = proven_range.fitted_quadratics((samples[mask] - p.middle) / p.half, misses[mask],
                                                              held_back[mask])
            for p in to_test:
                c, b, A, epsilon = p.quadratics
                for point in fitting[inside(fitting, p.low, p.high)]:
                    values = second_gate.quadratic_values(c, b, A, (point - p.middle) / p.half)
                    excluded += int(np.any(np.abs(values) > problem.u * (1 + SIMULATION_NOISE) + epsilon))
            # items 3 and 4: the face tests and the local search with u
            failed, passed_now = [], 0
            for p in to_test:
                c, b, A, epsilon = p.quadratics
                wider = problem.u + epsilon
                for k, side, sign in open_faces(p, low, high, low_inside, high_inside):
                    status, w = face_test(p, k, sign, wider)
                    if status in PASSED:
                        p.passed.add((k, side))
                        passed_now += 1
                        continue
                    start = np.zeros(n) if w is None else w
                    point, value_u = second_gate.best_point_on_face(c, b, A, problem.u, start, k, sign)
                    value_wider = float(np.max(np.abs(second_gate.quadratic_values(c, b, A, point)) / wider))
                    failed.append({"piece": p, "k": k, "side": side, "status": status, "w": point,
                                   "in_u": value_u, "in_wider": value_wider})
            face_points = np.array([f["piece"].middle + f["piece"].half * f["w"] for f in failed]).reshape(-1, n)
            face_miss = pr.misses(pool, problem, face_points) if len(failed) else np.empty((0, m))
            simulations += len(failed) * m
            grow, cut_votes, results = [], {}, {"fits": 0, "does not fit": 0}
            for f, point, miss in zip(failed, face_points, face_miss):
                p = f["piece"]
                c, b, A, epsilon = p.quadratics
                relative = np.abs(miss) / problem.u
                worst = int(np.nanargmax(relative)) if np.any(np.isfinite(relative)) else \
                    int(np.argmax(np.abs(second_gate.quadratic_values(c, b, A, f["w"])) / problem.u))
                if np.all(pr.fits(miss[None, :], problem)):
                    result = "fits"
                    fitting = np.vstack([fitting, point])
                    sources = np.append(sources, f"face round {round_number}")
                    grow.append((f["k"], f["side"]))
                else:
                    result = "does not fit"
                    samples = np.vstack([samples, point])
                    misses = np.vstack([misses, miss])
                    held_back = np.append(held_back, False)
                    change = change_along(b, A, worst)
                    cut_votes[p.number] = cut_votes.get(p.number, 0) + change / change.max()
                results[result] += 1
                face_rows.append({"round": round_number, "piece": p.number, "parameter_row": problem.rows[f["k"]],
                                  "side": f["side"], "relaxation": f["status"],
                                  "largest_quadratic_in_u": f["in_u"], "largest_quadratic_in_wider": f["in_wider"],
                                  "result": result, "largest_miss_in_u": float(np.nanmax(relative)),
                                  "worst_measurement_row": problem.measurements.index[worst],
                                  "worst_epsilon_over_u": epsilon[worst] / problem.u[worst],
                                  "worst_quadratic_error_in_u": abs(second_gate.quadratic_values(c, b, A, f["w"])[worst]
                                                                    - miss[worst]) / problem.u[worst]})
            # item 4: the cuts
            for p in [p for p in pieces if p.number in cut_votes]:
                j = int(np.argmax(cut_votes[p.number]))
                cut = (p.low[j] + p.high[j]) / 2
                pieces.remove(p)
                for part_low, part_high in ((p.low, np.where(np.arange(n) == j, cut, p.high)),
                                            (np.where(np.arange(n) == j, cut, p.low), p.high)):
                    pieces.append(Piece(next_number, p.number, round_number + 1, part_low.copy(), part_high.copy(),
                                        set(p.passed), cut_row=problem.rows[j]))
                    next_number += 1
            # item 4: the growth. The grown outer box becomes one piece, and its new part gets the samples.
            grown_low, grown_high = low.copy(), high.copy()
            for k, side in dict.fromkeys(grow):
                width = high[k] - low[k]
                if side == "low":
                    grown_low[k] = max(low[k] - GROWTH * width, problem.low[k])
                else:
                    grown_high[k] = min(high[k] + GROWTH * width, problem.high[k])
            grown = int(np.sum(grown_low < low) + np.sum(grown_high > high))
            if grown:
                pieces = [Piece(next_number, -1, round_number + 1, grown_low, grown_high, old_box=(low, high))]
                next_number += 1
                low, high = grown_low, grown_high
            ratio = np.concatenate([p.quadratics[3] / problem.u for p in to_test])   # the pieces of this round
            rounds.append({"mechanism": name, "round": round_number, "pieces": len(pieces),
                           "pieces_tested": len(to_test), "new_samples": sum(counts),
                           "simulations_so_far": simulations, "faces_passed": passed_now, "faces_failed": len(failed),
                           "face_points_fit": results["fits"], "face_points_do_not_fit": results["does not fit"],
                           "cuts": len(cut_votes), "growths": grown,
                           "epsilon_over_u_median": np.median(ratio),
                           "epsilon_over_u_90": np.percentile(ratio, 90), "epsilon_over_u_largest": ratio.max(),
                           "fitting_points": len(fitting), "fitting_points_excluded_by_quadratics": excluded,
                           "seconds": time.perf_counter() - started})
            for p in pieces:
                largest_ratio = (p.quadratics[3] / problem.u).max() if p.quadratics is not None else np.nan
                piece_rows.append({"round": round_number, "piece": p.number, "parent": p.parent,
                                   "made_in_round": p.made_in_round, "cut_row": p.cut_row,
                                   "fitted": p.quadratics is not None,
                                   "samples": int(inside(samples, p.low, p.high).sum()),
                                   "faces_passed": len(p.passed), "epsilon_over_u_largest": largest_ratio,
                                   "volume_over_outer": float(np.prod((p.high - p.low) / (high - low)))})
            for k in range(n):
                bound_rows.append({"round": round_number, "parameter_row": problem.rows[k], "low": low[k],
                                   "high": high[k], "box_over_allowed": (high[k] - low[k]) / problem.width[k],
                                   "fitting_low": fitting[:, k].min(), "fitting_high": fitting[:, k].max()})
            write_tables(folder, rounds, face_rows, piece_rows, bound_rows)
            np.savez_compressed(folder / "samples.npz", point=samples, miss=misses, held_back=held_back)
            np.savez_compressed(folder / "fitting.npz", point=fitting, source=sources)
            np.savez_compressed(folder / "pieces.npz", number=[p.number for p in pieces],
                                low=np.array([p.low for p in pieces]), high=np.array([p.high for p in pieces]))
            print(pd.DataFrame(rounds).iloc[-1].to_string() + "\n", flush=True)
            if len(pieces) > MOST_PIECES:
                stop = f"more than {MOST_PIECES} pieces"
                break
        else:
            stop = f"{MOST_ROUNDS} rounds"
    print(f"The test stops: {stop}.", flush=True)
    if stop == "no open face":
        write_outer_bounds(problem, pieces, low, high, fitting, folder)


def write_tables(folder, rounds, face_rows, piece_rows, bound_rows):
    """Write the tables of the test, at full precision."""
    for table, rows in (("rounds", rounds), ("faces", face_rows), ("pieces", piece_rows), ("bounds", bound_rows)):
        pd.DataFrame(rows).to_csv(folder / f"{table}.csv", index=False, float_format=core.FULL_PRECISION)


def write_outer_bounds(problem, pieces, low, high, fitting, folder):
    """Write the outer bounds of each parameter (item 5) with the guard of step 10. The relaxation of a piece runs
    only when the limit of the piece is more extreme than the bound of the pieces before it."""
    n, rows = len(low), []
    for k in range(n):
        bounds = {}
        for side, sign in SIDES:
            best = None
            for p in sorted(pieces, key=lambda p: -sign * (p.high[k] if sign > 0 else p.low[k])):
                limit = p.high[k] if sign > 0 else p.low[k]
                if best is not None and sign * limit <= sign * best:
                    break
                value = limit if p.quadratics is None else relaxed_bound(p, k, sign, problem.u + p.quadratics[3])
                if value is not None and (best is None or sign * value > sign * best):
                    best = value
            bounds[side] = np.nan if best is None else best
        tolerance = proven_range.BOUND_TOLERANCE * (high[k] - low[k]) / 2
        rows.append({"parameter_row": problem.rows[k], "outer_box_low": low[k], "outer_box_high": high[k],
                     "outer_low": bounds["low"], "outer_high": bounds["high"],
                     "fitting_low": fitting[:, k].min(), "fitting_high": fitting[:, k].max(),
                     "gap_over_fitting_width": ((fitting[:, k].min() - bounds["low"]) +
                                                (bounds["high"] - fitting[:, k].max())) /
                                               (fitting[:, k].max() - fitting[:, k].min()),
                     "excludes_fitting": bool(bounds["low"] > fitting[:, k].min() + tolerance or
                                              bounds["high"] < fitting[:, k].max() - tolerance)})
    table = pd.DataFrame(rows)
    table.to_csv(folder / "outer_bounds.csv", index=False, float_format=core.FULL_PRECISION)
    print(table.to_string(), flush=True)


if __name__ == "__main__":
    try:
        main(sys.argv[1] if len(sys.argv) > 1 else "GRI-Mech 3.0")
    finally:
        fit_test.close_pool()                    # the MPI pool, when there is one
