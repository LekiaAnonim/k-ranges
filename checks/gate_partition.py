"""Gate test 5 (PLAN.md, "Gate test 5: an adaptive partition of the allowed box"): a partition of all of the allowed
box into pieces, where the work of each round goes only to the pieces that give an end of a proven range.

F is the set of points of the active parameters where the group of the mechanism fits: |miss_i| <= u_i for every
measurement i, in direct simulation. The pieces fill the allowed box with no gap. Each piece that has quadratics gets
the relaxation of step 10 with u + epsilon and the RLT conditions. When the relaxation has no solution, the piece is
removed. Otherwise the relaxation gives the lowest and the highest value of each parameter in the piece. A piece
without quadratics gives its box limits. The proven range of a parameter goes from the lowest to the highest of these
values over the pieces that stay. Because the pieces fill the allowed box, this range needs no face test, and no part
of F can be at a place that the test does not see. The one condition is that epsilon is a bound of the error of the
quadratics.

  1. The start. The pieces of gate test 3 (THIRD_GATE_FOLDER) fill its outer box. The slabs of gate test 4
     (gate_cut_boxes.new_part_boxes from the outer box to the allowed box) fill the rest. The slabs that gate test 4
     removed stay removed. The samples of gate tests 3 and 4 are the first samples. The samples of gate test 1 are
     already in the samples of gate test 3.
  2. The ends decide the work. An end is settled when the proven end is within END_TOLERANCE of the allowed width of
     the verified end (the lowest or the highest known fitting point). For each end that is not settled, the round
     works on the largest piece that gives that end (within TIE_TOLERANCE of the allowed width). A piece without
     quadratics gets its first quadratics. A piece with quadratics is cut into two halves, and each half gets
     quadratics.
  3. The quadratics of a piece. The set of measurements of a new piece is each measurement that the samples inside
     the piece already fit for free, and the FIRST_MEASUREMENTS measurements with the largest smallest |miss| / u at
     the samples inside the piece. When fewer than PILOT_SAMPLES samples inside the piece have all measurements, the
     piece first gets pilot samples with all measurements. A half keeps the quadratics of its piece in its own
     coordinates (gate_cut_boxes.quadratics_on_part). The measurements of a half that get new samples are the
     measurements that joined the set at the point test, then the measurements with the largest epsilon / u above
     REFIT_ABOVE, at most FILL_MEASUREMENTS in all. Uniform samples fill the piece to TOTAL_SAMPLES for each of these
     measurements. For each measurement, the piece keeps the quadratic with the smaller epsilon. A measurement with
     epsilon above WEAK_ABOVE u keeps its condition: the condition is correct, but weak.
  4. The point test. For each end that is not settled, direct simulation with all measurements tests the point of
     the relaxation of the piece at that bound. When the group fits, the point is a new fitting point. When it does
     not fit, the error of each quadratic at the point is |q_i - miss_i|. When this error is more than epsilon_i,
     epsilon_i becomes EPSILON_GROWTH times this error, and the relaxations of the piece are solved again. The
     ADDED_MEASUREMENTS measurements with the largest |miss| / u that are not in the set join the set at the next
     cut. The measurement with the largest error decides the next cut. The point becomes a sample. The point tests
     repeat at most POINT_PASSES times in a round, because a larger epsilon gives new points.
  5. The cut. A piece is cut into two halves along the parameter with the largest change of the quadratic of the
     measurement of item 4 over the piece (gate_cut_boxes.change_along). A piece without a point test is cut along
     the parameter where it is widest over the allowed width.
  6. The test stops after MOST_ROUNDS rounds, at BUDGET simulations, when all ends are settled, or when a removed
     piece contains a known fitting point (then epsilon is not a bound).

The decision rule of PLAN.md uses the part of the gap that each end closes. The gap of an end is from the allowed end
to the verified end.

This check writes into <out>/gate_partition/<mechanism file stem>/: rounds.csv (one row per round), ends.csv (one row
per round and end), pieces.csv (one row for each fit of a piece), points.csv (one row per point test), samples.npz,
fitting.npz and state.pkl (all pieces, for a continuation of a stopped test).
run (from k_ranges): python -m checks.gate_partition [MECHANISM] [--most-rounds N] [--budget N] [--most-ends N]
                     [--folder NAME]
"""
import argparse
import pickle
import time
from dataclasses import dataclass, field

import numpy as np
import pandas as pd

from checks import gate_cut_boxes as third_gate
from checks import gate_global_search as fourth_gate
from checks import gate_growing_box as second_gate
from minimal import core
from minimal import fit_test
from minimal import job
from minimal import problem as pr
from minimal import proven_range
from minimal import walk_to_corners

THIRD_GATE_FOLDER = "gate_cut_boxes_new_part"
FOURTH_GATE_FOLDER = "gate_global_search"
FOLDER = "gate_partition"
FIRST_MEASUREMENTS = 40
ADDED_MEASUREMENTS = 20
FILL_MEASUREMENTS = 60
PILOT_SAMPLES = 20
REFIT_ABOVE = 0.2
WEAK_ABOVE = 0.3                 # rule 5 of PLAN.md, "How a surrogate is used"
EPSILON_GROWTH = 1.2             # as in step 10
SAMPLES_PER_TERM = 3
HELD_BACK_EVERY = 5
END_TOLERANCE = 1e-3             # of the allowed width
TIE_TOLERANCE = 1e-6             # of the allowed width
MOST_ROUNDS = 3
BUDGET = 3_000_000
SEED = 20261214
POINT_PASSES = 3                 # the most passes of point tests in a round (item 4)


@dataclass(eq=False)
class Piece:
    """One box of the partition. A piece without quadratics gives its box limits."""
    number: int
    parent: int
    made_in_round: int
    low: np.ndarray
    high: np.ndarray
    measured: np.ndarray = None                   # the measurements of the set (indices into the group), increasing
    quadratics: tuple = None                      # c, b, A, epsilon of the measurements of the set
    kept: tuple = None                            # after a cut: the quadratics of the piece, in the coordinates of the half
    kept_measured: np.ndarray = None              # after a cut: the measurements of kept
    added: np.ndarray = field(default_factory=lambda: np.empty(0, dtype=int))
    cut_measurement: int = None                   # the measurement with the largest error at the last point test
    bound_low: np.ndarray = None                  # the relaxed bounds (box limits without quadratics)
    bound_high: np.ndarray = None
    point_low: np.ndarray = None                  # the point of the relaxation at each bound (NaN rows without one)
    point_high: np.ndarray = None
    tested: set = field(default_factory=set)      # the bounds (k, side) whose point had a test since the last solve
    removed: bool = False

    def __post_init__(self):
        if self.bound_low is None:
            self.box_bounds()

    def box_bounds(self):
        """Set the bounds of the piece to its box limits, with no points."""
        n = len(self.low)
        self.bound_low, self.bound_high = self.low.copy(), self.high.copy()
        self.point_low, self.point_high = np.full((n, n), np.nan), np.full((n, n), np.nan)
        self.tested = set()

    @property
    def middle(self):
        return (self.low + self.high) / 2

    @property
    def half(self):
        return (self.high - self.low) / 2

    @property
    def volume(self):
        return float(np.prod(self.high - self.low))

    def bound(self, k, side):
        return (self.bound_low if side == "low" else self.bound_high)[k]

    def point(self, k, side):
        return (self.point_low if side == "low" else self.point_high)[k]


def starting_pieces(problem, out):
    """Return the pieces of item 1 and the next piece number. The slabs get the numbers of gate test 4, and a slab
    that gate test 4 removed is removed here."""
    third = np.load(out / THIRD_GATE_FOLDER / problem.stem / "pieces.npz")
    pieces = [Piece(int(number), -1, 0, low.copy(), high.copy())
              for number, low, high in zip(third["number"], third["low"], third["high"])]
    outer_low, outer_high = third["low"].min(axis=0), third["high"].max(axis=0)
    fourth = pd.read_csv(out / FOURTH_GATE_FOLDER / problem.stem / "pieces.csv")
    fourth = fourth[fourth["round"] == 0].set_index("piece")
    number = int(third["number"].max()) + 1
    slabs = third_gate.new_part_boxes(outer_low, outer_high, problem.low, problem.high)
    assert len(slabs) == len(fourth) and fourth.index.min() == number, "the slabs are not those of gate test 4"
    for low, high in slabs:
        slab = Piece(number, -1, 0, low, high)
        slab.removed = bool(fourth.at[number, "removed"])
        pieces.append(slab)
        number += 1
    return pieces, number


def starting_samples(problem, out):
    """Return the samples of gate tests 3 and 4: points, misses (NaN for a measurement that a sample does not have)
    and held-back flags."""
    parts = []
    for folder in (THIRD_GATE_FOLDER, FOURTH_GATE_FOLDER):
        data = np.load(out / folder / problem.stem / "samples.npz")
        assert third_gate.same_problem(data, problem, "miss"), f"the samples of {folder} are for another problem"
        parts.append((data["point"], data["miss"], data["held_back"].astype(bool)))
    return tuple(np.concatenate(p) for p in zip(*parts))


def proven_ends(pieces):
    """Return the proven low and high end of each parameter over the pieces that stay."""
    staying = [p for p in pieces if not p.removed]
    return (np.min([p.bound_low for p in staying], axis=0), np.max([p.bound_high for p in staying], axis=0))


def holder(pieces, k, side, end, width):
    """Return the largest piece that stays and gives the end (k, side)."""
    tie = TIE_TOLERANCE * width[k]
    holders = [p for p in pieces if not p.removed and abs(p.bound(k, side) - end) <= tie]
    return max(holders, key=lambda p: p.volume)


def open_ends(pieces, fitting, width, most_ends):
    """Return the ends that are not settled, at most most_ends of them: (k, side, proven end, piece)."""
    low, high = proven_ends(pieces)
    verified_low, verified_high = fitting.min(axis=0), fitting.max(axis=0)
    ends = []
    for k in range(len(width)):
        for side, end, verified in (("low", low[k], verified_low[k]), ("high", high[k], verified_high[k])):
            if abs(end - verified) > END_TOLERANCE * width[k]:
                ends.append((k, side, end, holder(pieces, k, side, end, width)))
    return ends[:most_ends]


def usable_counts(misses_inside, held_back_inside):
    """Return the number of usable fit samples and held-back samples of each measurement."""
    usable = np.isfinite(misses_inside)
    return np.sum(usable & ~held_back_inside[:, None], axis=0), np.sum(usable & held_back_inside[:, None], axis=0)


def fill_points(rng, piece, count):
    """Return count uniform points of the piece and their held-back flags."""
    points = piece.low + (piece.high - piece.low) * rng.random((count, len(piece.low)))
    return points, np.arange(count) % HELD_BACK_EVERY == 0


def fit(piece, samples, misses, held_back, u, terms):
    """Set the set and the quadratics of the piece (item 3). A new fit replaces a kept quadratic only when its epsilon
    is smaller. A measurement with neither leaves the set."""
    mask = third_gate.inside(samples, piece.low, piece.high)
    train, test = usable_counts(misses[mask], held_back[mask])
    enough = np.flatnonzero((train >= terms) & (test >= 1))
    old = {} if piece.kept is None else {row: i for i, row in enumerate(piece.kept_measured)}
    wanted = np.union1d(piece.measured if piece.measured is not None else np.empty(0, dtype=int), piece.added)
    measured = np.array(sorted(set(wanted) & (set(enough) | set(old))), dtype=int)
    refit = np.intersect1d(measured, enough)
    w = (samples[mask] - piece.middle) / piece.half
    new = proven_range.fitted_quadratics(w, misses[mask][:, refit], held_back[mask]) if len(refit) else None
    n, count = len(piece.low), len(measured)
    c, b, A, epsilon = np.zeros(count), np.zeros((count, n)), np.zeros((count, n, n)), np.full(count, np.inf)
    for j, row in enumerate(measured):
        if row in old:
            i = old[row]
            c[j], b[j], A[j], epsilon[j] = (piece.kept[0][i], piece.kept[1][i], piece.kept[2][i], piece.kept[3][i])
    for i, row in enumerate(refit):
        j = int(np.searchsorted(measured, row))
        if new[3][i] < epsilon[j]:
            c[j], b[j], A[j], epsilon[j] = new[0][i], new[1][i], new[2][i], new[3][i]
    piece.measured, piece.quadratics = measured, (c, b, A, epsilon)
    piece.kept = piece.kept_measured = None
    piece.added = np.empty(0, dtype=int)


def solve(piece, u):
    """Solve the removal test and the relaxed bounds of the piece. A bound without a usable solution is the limit of
    the piece. Return the statuses."""
    piece.box_bounds()
    if piece.quadratics is None or len(piece.measured) == 0:
        return {"removal": "no quadratics"}
    c, b, A, epsilon = piece.quadratics
    wider = u[piece.measured] + epsilon
    program, _ = second_gate.relaxation_with_products(c, b, A, wider, np.zeros(len(piece.low)))
    status = fourth_gate.solved_status(program)
    statuses = {"removal": status}
    if status in third_gate.PASSED:
        piece.removed = True
        return statuses
    for k in range(len(piece.low)):
        for side, sign in (("low", -1.0), ("high", 1.0)):
            program, w = second_gate.relaxation_with_products(c, b, A, wider, -sign * np.eye(len(piece.low))[k])
            result = fourth_gate.solved_status(program)
            statuses[(k, side)] = result
            if result in proven_range.FEASIBLE and w.value is not None:
                point = piece.middle + piece.half * np.clip(w.value, -1.0, 1.0)
                (piece.bound_low if side == "low" else piece.bound_high)[k] = point[k]
                (piece.point_low if side == "low" else piece.point_high)[k] = point
    return statuses


def cut(piece, number, round_number, allowed_width):
    """Return the two halves of a piece (item 5) and the parameter of the cut."""
    n = len(piece.low)
    if piece.cut_measurement is not None and piece.quadratics is not None and piece.cut_measurement in piece.measured:
        i = int(np.searchsorted(piece.measured, piece.cut_measurement))
        k = int(np.argmax(third_gate.change_along(piece.quadratics[1], piece.quadratics[2], i)))
    else:
        k = int(np.argmax((piece.high - piece.low) / allowed_width))
    middle = (piece.low[k] + piece.high[k]) / 2
    halves = []
    for part_low, part_high in ((piece.low, np.where(np.arange(n) == k, middle, piece.high)),
                                (np.where(np.arange(n) == k, middle, piece.low), piece.high)):
        half = Piece(number + len(halves), piece.number, round_number, part_low.copy(), part_high.copy(),
                     measured=piece.measured.copy(), added=piece.added.copy())
        half.kept = third_gate.quadratics_on_part(piece.quadratics, piece.low, piece.high, part_low, part_high)
        half.kept_measured = piece.measured.copy()
        halves.append(half)
    return halves, k


def first_set(piece, samples, misses, u):
    """Return the FIRST_MEASUREMENTS measurements with the largest smallest |miss| / u at the samples inside the
    piece, among the measurements with at least PILOT_SAMPLES finite misses inside it."""
    mask = third_gate.inside(samples, piece.low, piece.high)
    inside = misses[mask]
    candidates = np.sum(np.isfinite(inside), axis=0) >= PILOT_SAMPLES
    chosen = fourth_gate.first_set(np.where(candidates[None, :], inside, np.nan), u, FIRST_MEASUREMENTS)
    return chosen[candidates[chosen]]


def fill_columns(piece, u):
    """Return the measurements of a piece that get new samples (item 3). A piece without kept quadratics fills only
    its added measurements; for a new piece, these are the first set."""
    columns = list(piece.added)
    if piece.kept is None:
        return np.array(sorted(columns), dtype=int)
    ratio = piece.kept[3] / u[piece.kept_measured]
    for j in np.argsort(-ratio, kind="stable"):
        if len(columns) >= FILL_MEASUREMENTS or ratio[j] <= REFIT_ABOVE:
            break
        if piece.kept_measured[j] not in columns:
            columns.append(int(piece.kept_measured[j]))
    return np.array(sorted(columns), dtype=int)


def needed_samples(piece, samples, misses, held_back, columns, total):
    """Return the number of new samples that give each measurement of columns total samples inside the piece, with
    one held-back sample in HELD_BACK_EVERY, and the measurements of columns that have fewer than total samples. Only
    these measurements get the new samples."""
    if len(columns) == 0:
        return 0, columns
    mask = third_gate.inside(samples, piece.low, piece.high)
    train, test = usable_counts(misses[mask][:, columns], held_back[mask])
    have = train + test
    short = columns[have < total]
    return (int(total - np.min(have)) if len(short) else 0), short


def main(name, most_rounds, budget, most_ends, folder_name):
    out = job.OUT
    rng = np.random.default_rng(SEED)
    problem, _ = walk_to_corners.group_problem(name, out)
    folder = out / folder_name / problem.stem
    folder.mkdir(parents=True, exist_ok=True)
    n, m, u, width = len(problem.rows), len(problem.u), problem.u, problem.width
    terms = (n + 1) * (n + 2) // 2
    total = int(np.ceil(SAMPLES_PER_TERM * terms * HELD_BACK_EVERY / (HELD_BACK_EVERY - 1)))
    allowed_volume = float(np.prod(width))
    state_file = folder / "state.pkl"
    if state_file.exists():
        with open(state_file, "rb") as handle:
            state = pickle.load(handle)
        print(f"{name}: continuation after round {state['round'] - 1}", flush=True)
        saved = np.load(folder / "samples.npz")
        samples, misses, held_back = saved["point"], saved["miss"], saved["held_back"].astype(bool)
        saved = np.load(folder / "fitting.npz")
        fitting, sources = saved["point"], saved["source"]
    else:
        pieces, number = starting_pieces(problem, out)
        samples, misses, held_back = starting_samples(problem, out)
        saved = np.load(out / FOURTH_GATE_FOLDER / problem.stem / "fitting.npz")
        fitting, sources = saved["point"], saved["source"]
        state = {"pieces": pieces, "number": number, "round": 0, "simulations": 0,
                 "rows": {"rounds": [], "ends": [], "pieces": [], "points": []}}
    pieces, rows = state["pieces"], state["rows"]
    print(f"{name}: {sum(not p.removed for p in pieces)} pieces stay, {sum(p.removed for p in pieces)} removed, "
          f"{len(samples)} samples, {len(fitting)} fitting points; {total} samples for each quadratic", flush=True)

    def simulated(points, columns):
        state["simulations"] += len(points) * len(columns)
        return fourth_gate.simulated(pool, problem, points, columns)

    def add_samples(points, new_misses, back):
        nonlocal samples, misses, held_back
        samples, misses = np.vstack([samples, points]), np.vstack([misses, new_misses])
        held_back = np.concatenate([held_back, back])

    def save():
        """Write the tables, the samples, the fitting points and the state. A state saved inside a round has halves
        without quadratics; they give their box limits, and a continuation fits them when they give an end."""
        for table, table_rows in rows.items():
            pd.DataFrame(table_rows).to_csv(folder / f"{table}.csv", index=False, float_format=core.FULL_PRECISION)
        np.savez_compressed(folder / "samples.npz", point=samples, miss=misses, held_back=held_back)
        np.savez_compressed(folder / "fitting.npz", point=fitting, source=sources)
        with open(state_file, "wb") as handle:
            pickle.dump(state, handle)

    stop = None
    with fit_test.simulation_pool() as pool:
        while state["round"] < most_rounds:
            round_number, started = state["round"], time.perf_counter()
            ends = open_ends(pieces, fitting, width, most_ends)
            if not ends:
                stop = "all ends are settled"
                break
            # item 2: the pieces of this round
            work = list(dict.fromkeys(piece for _, _, _, piece in ends))
            to_fit = []
            for piece in work:
                if piece.quadratics is None:
                    to_fit.append(piece)
                    continue
                halves, k = cut(piece, state["number"], round_number + 1, width)
                state["number"] += 2
                pieces.remove(piece)
                pieces.extend(halves)
                to_fit.extend(halves)
                rows["pieces"].append({"round": round_number, "piece": piece.number, "event": "cut",
                                       "cut_parameter_row": problem.rows[k]})
            # item 3: the sets, the samples and the quadratics
            new_fitting = 0
            for piece in to_fit:
                if piece.measured is None:
                    mask = third_gate.inside(samples, piece.low, piece.high)
                    complete = int(np.sum(np.all(np.isfinite(misses[mask]), axis=1)))
                    if complete < PILOT_SAMPLES:
                        if state["simulations"] + (PILOT_SAMPLES - complete) * m > budget:
                            stop = f"the budget of {budget} simulations"
                            save()
                            break
                        points, back = fill_points(rng, piece, PILOT_SAMPLES - complete)
                        add_samples(points, simulated(points, np.arange(m)), back)
                    train, test = usable_counts(misses[third_gate.inside(samples, piece.low, piece.high)],
                                                held_back[third_gate.inside(samples, piece.low, piece.high)])
                    free = np.flatnonzero((train >= terms) & (test >= 1))
                    first = first_set(piece, samples, misses, u)
                    piece.measured = np.union1d(free, first).astype(int)
                    piece.added = np.asarray(first, dtype=int)
                count, columns = needed_samples(piece, samples, misses, held_back, fill_columns(piece, u), total)
                if state["simulations"] + count * len(columns) > budget:
                    stop = f"the budget of {budget} simulations"
                    save()
                    break
                if count:
                    points, back = fill_points(rng, piece, count)
                    add_samples(points, simulated(points, columns), back)
                fit(piece, samples, misses, held_back, u, terms)
                statuses = solve(piece, u)
                ratio = piece.quadratics[3] / u[piece.measured] if len(piece.measured) else np.array([np.nan])
                rows["pieces"].append({
                    "round": round_number, "piece": piece.number, "event": "fit", "parent": piece.parent,
                    "volume_over_allowed": piece.volume / allowed_volume, "measurements": len(piece.measured),
                    "new_samples": count, "filled_measurements": len(columns),
                    "epsilon_over_u_median": float(np.median(ratio)), "epsilon_over_u_largest": float(np.max(ratio)),
                    "weak_conditions": int(np.sum(ratio > WEAK_ABOVE)), "removal": statuses["removal"],
                    "removed": piece.removed,
                    "bounds_from_piece_limits": sum(s not in proven_range.FEASIBLE
                                                    for key, s in statuses.items() if key != "removal")})
                print(f"  piece {piece.number}: {len(piece.measured)} measurements, {count} new samples, epsilon / u "
                      f"median {np.median(ratio):.3f} largest {np.max(ratio):.2f}, {statuses['removal']}"
                      f"{', removed' if piece.removed else ''}", flush=True)
            if stop:
                break
            # item 4: the point tests at the ends
            changed, passes = True, 0
            while changed and passes < POINT_PASSES:
                changed, passes = False, passes + 1
                for k, side, end, piece in open_ends(pieces, fitting, width, most_ends):
                    point = piece.point(k, side)
                    if piece.quadratics is None or (k, side) in piece.tested or not np.all(np.isfinite(point)):
                        continue
                    if state["simulations"] + m > budget:
                        stop = f"the budget of {budget} simulations"
                        break        # the round still ends with its report
                    miss = simulated(point[None, :], np.arange(m))[0]
                    piece.tested.add((k, side))
                    fits = bool(np.all(np.isfinite(miss)) and np.all(pr.fits(miss[None, :], problem)))
                    row = {"round": round_number, "piece": piece.number, "parameter_row": problem.rows[k],
                           "side": side, "bound": end, "fits": fits,
                           "largest_miss_in_u": float(np.nanmax(np.abs(miss) / u))}
                    if fits:
                        fitting, sources = np.vstack([fitting, point]), np.append(sources, f"point round {round_number}")
                        new_fitting += 1
                    else:
                        add_samples(point[None, :], miss[None, :], np.array([False]))
                        c, b, A, epsilon = piece.quadratics
                        w = (point - piece.middle) / piece.half
                        error = np.abs(second_gate.quadratic_values(c, b, A, w) - miss[piece.measured])
                        known = np.isfinite(error)
                        grow = known & (error > epsilon)
                        row["epsilon_grown"] = int(grow.sum())
                        if np.any(known):
                            piece.cut_measurement = int(piece.measured[np.argmax(np.where(known, error, -np.inf))])
                            row["largest_error_in_u"] = float(np.max(error[known] / u[piece.measured][known]))
                        relative = np.abs(miss) / u
                        candidates = np.setdiff1d(np.flatnonzero(np.isfinite(relative)), piece.measured)
                        piece.added = np.union1d(piece.added, candidates[np.argsort(-relative[candidates],
                                                                                   kind="stable")[:ADDED_MEASUREMENTS]])
                        if np.any(grow):
                            epsilon = epsilon.copy()
                            epsilon[grow] = EPSILON_GROWTH * error[grow]
                            piece.quadratics = (c, b, A, epsilon)
                            solve(piece, u)
                            changed = True
                    rows["points"].append(row)
                if stop:
                    break
            # the report of the round
            removed = [p for p in pieces if p.removed]
            in_removed = sum(int(np.any(third_gate.inside(fitting, p.low, p.high))) for p in removed)
            low, high = proven_ends(pieces)
            verified_low, verified_high = fitting.min(axis=0), fitting.max(axis=0)
            for k in range(n):
                for side, end, verified, allowed in (("low", low[k], verified_low[k], problem.low[k]),
                                                     ("high", high[k], verified_high[k], problem.high[k])):
                    gap = abs(allowed - verified)
                    rows["ends"].append({"round": round_number, "parameter_row": problem.rows[k], "side": side,
                                         "allowed": allowed, "proven": end, "verified": verified,
                                         "gap_closed": abs(allowed - end) / gap if gap > 0 else np.nan})
            rows["rounds"].append({"mechanism": name, "round": round_number, "ends_open": len(ends),
                                   "pieces_worked": len(work), "pieces_fitted": len(to_fit),
                                   "pieces_staying": sum(not p.removed for p in pieces), "pieces_removed": len(removed),
                                   "removed_volume_over_allowed": sum(p.volume for p in removed) / allowed_volume,
                                   "new_fitting_points": new_fitting, "removed_pieces_with_fitting_points": in_removed,
                                   "simulations_so_far": state["simulations"], "seconds": time.perf_counter() - started})
            state["round"] += 1
            save()
            print(pd.DataFrame(rows["rounds"]).iloc[-1].to_string(), flush=True)
            this_round = pd.DataFrame(rows["ends"])
            this_round = this_round[this_round["round"] == round_number]
            print(this_round.pivot(index="side", columns="parameter_row", values="gap_closed").round(3).to_string()
                  + "\n", flush=True)
            if in_removed:
                stop = "a removed piece contains a fitting point: epsilon is not a bound"
                break
            if stop:
                break
        else:
            stop = f"{most_rounds} rounds"
    print(f"The test stops: {stop}.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("mechanism", nargs="?", default="GRI-Mech 3.0")
    parser.add_argument("--most-rounds", type=int, default=MOST_ROUNDS)
    parser.add_argument("--budget", type=int, default=BUDGET)
    parser.add_argument("--most-ends", type=int, default=34)
    parser.add_argument("--folder", default=FOLDER)
    arguments = parser.parse_args()
    try:
        main(arguments.mechanism, arguments.most_rounds, arguments.budget, arguments.most_ends, arguments.folder)
    finally:
        fit_test.close_pool()
