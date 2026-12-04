"""Step 9 finds the verified range of each active parameter: its lowest and its highest value at which every
measurement of the group fits, |ln tau_sim - ln tau_meas| <= u, checked by direct simulation at each end.

The search uses quadratic surrogates (step 8b), and it never uses a surrogate outside the region where it was fitted.
The region is a union of pieces. Each piece is a box in the directions z of region.ridge_region, cut to the
allowed box, with its own samples and its own quadratic for each measurement. The first piece is the region of
step 8a. Thus the region could set a range if an end stopped at its edge. The region loop prevents this:

1. For each piece, a measurement of the group whose held-back error is more than SPLIT_LIMIT uncertainties makes
   the piece too large for one quadratic. The piece is cut into two halves along its longest direction, and each
   half gets new samples and new quadratics (at most MOST_PIECES pieces). SPLIT_LIMIT finds only large errors. A
   smaller limit (0.1) did not work in the laptop test: Glarborg needed six halvings for one piece, because the
   error comes from many directions together and a cut halves only one direction. The surrogate only shows where
   an end is; direct simulation sets the end (item 4).
2. For each active parameter and each side, SLSQP finds the lowest (highest) value with every surrogate miss of
   the group inside its uncertainty, in each piece. The end is the most extreme result over the pieces. SLSQP needs
   a start point that fits by the surrogate. The start point of step 8a can fail this test, because step 8a puts
   some measurements on the edge of their uncertainty and the surrogate has a small error. Thus each piece first
   gets its point of least miss: the point where the largest surrogate |miss| / u of the group is smallest. When
   this value is more than 1, no point of the piece fits by the surrogate, and the log says so.
3. An end can lie on a face of its piece. When no other piece is on the far side of that face, and the far side
   is inside the allowed box, the region must become larger there: a new piece is added next to that face. It is
   REGION_GROWTH times the width of the first region in that direction long, and it has the cross-section of the
   piece. Then steps 1 to 3 repeat. After MOST_GROWTHS rounds that add pieces, the loop stops and the ranges are
   marked as not complete.
4. Direct simulation sets each end. The search uses the line from an anchor through the surrogate end. The anchor
   is a point that fits in direct simulation: the SLSQP start of the end, or else the start point of step 8a. The
   start point of step 8a is also the anchor when SLSQP did not move from its start (the line has no length).
   When the surrogate end does not fit, the true end is between the anchor and the surrogate end. When it fits,
   the search moves outward along the line (OUTWARD_FIRST of the line length, then two times more at each step)
   until a point does not fit or the line reaches the allowed box. Then bisection finds the last point that fits.
   It stops when the interval is shorter than END_TOLERANCE of the allowed width in each parameter. Thus each end
   fits every measurement of the group, and a point at most END_TOLERANCE further out on the line does not fit
   (or is outside the allowed box). The end is tight along its line only: it is an inner bound of the range.

How a piece is sampled (the "Scale" section of PLAN.md, changes 1 and 2). Hit-and-run draws the points of the piece
(the rules of step 8b). A measurement of the group with k active parameters in the piece is simulated at the first
SAMPLES_PER_TERM * T(k) - SAMPLES_PER_TERM * T(k) // HELD_BACK_EVERY fitted points (T(k) is the number of terms of a
full quadratic), thus its quadratic gets the samples that it needs and no more. Every measurement of the group is
simulated at all held-back points, as many as before: SAMPLES_PER_TERM * T(k_max) // HELD_BACK_EVERY, with k_max the
most active parameters of one measurement of the group. Thus the held-back error has the same strength as before. A
measurement outside the group is not simulated in a piece. Before it simulates, the piece takes the simulated samples
of earlier pieces where it can (reused_samples): a drawn point inside an earlier piece is replaced by an unused sample
of that piece that lies in the same part of the new piece. Both points are uniform in that part, thus the piece stays
uniformly sampled. The earlier pieces are the pieces of the region and the retired pieces (a piece that was cut into
halves or replaced by a larger piece), which the pieces file keeps.

At each end, the step also lists the other parameters that are within AT_LIMIT_FRACTION of an end of their allowed
range: such an end of the range comes from an allowed limit, not only from the data. It keeps the direct misses of
every measurement at each end, thus the report can give the misses outside the group.

Run start_point.py and surrogate.py first. This step writes, for each mechanism, <out>/<mechanism>_ranges.csv (one
row per active parameter), <out>/<mechanism>_ends.npz (the end points and their direct misses) and
<out>/<mechanism>_pieces.npz (the pieces with their samples and the retired pieces, so a new run does not
simulate them again).
usage (from k_ranges): python -m standard.verified_ranges [MECHANISM ...] [--region DIR] [--surrogates DIR] [--out DIR]
       defaults: every mechanism, results/start_point, results/surrogate, results/verified_ranges
       test:     python -m standard.verified_ranges --region results/start_point_test --surrogates results/surrogate_test
                 --out results/verified_ranges_test
The ranges of the shared group (step 8c) use the same functions; step 8c is not written yet.
"""
import argparse
import time
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass, field

import numpy as np
import pandas as pd
from scipy.optimize import minimize

from minimal import core
from minimal import fit_test
from minimal import parameter_space as space
from standard import region
from minimal import sensitivities as sens
from standard import start_point
from standard import surrogate

OUT = core.RESULTS / "verified_ranges"
SPLIT_LIMIT = 0.3                        # held-back error (measurement uncertainties) that cuts a piece
REGION_GROWTH = 0.5
MOST_GROWTHS = 10
MOST_PIECES = 32
OUTWARD_FIRST = 0.05                     # the first outward step, as a fraction of the line length
MOST_OUTWARD_STEPS = 40                  # enough doublings to reach the allowed box from a short line
END_TOLERANCE = 1e-3                     # the bisection stops at this fraction of the allowed width
MOST_BISECTIONS = 30
AT_LIMIT_FRACTION = 0.01
FACE_TOLERANCE = 1e-4                   # an end is on a face when it is this fraction of the piece width from it
FEASIBLE_TOLERANCE = 1e-7               # a constraint holds when it is violated by less than this (ln tau)


@dataclass
class Problem:
    """Everything that one mechanism and one group need: the active parameters (rows of the parameters table), the
    published point, the allowed box of the active parameters, the measurements with their uncertainty u and ln of the measured delay, the group (a mask over the measurements), the start point (active values), the slopes that set the active parameters of each measurement (step-7 S), and the frame of the first region."""
    name: str
    rows: np.ndarray
    published: pd.Series
    low: np.ndarray
    high: np.ndarray
    measurements: pd.DataFrame
    group: np.ndarray
    start: np.ndarray
    slopes: np.ndarray
    Vt: np.ndarray
    z_low: np.ndarray
    z_high: np.ndarray
    u: np.ndarray = field(init=False)
    ln_measured: np.ndarray = field(init=False)
    width: np.ndarray = field(init=False)
    centre: np.ndarray = field(init=False)
    half: np.ndarray = field(init=False)
    box_z_low: np.ndarray = field(init=False)
    box_z_high: np.ndarray = field(init=False)

    def __post_init__(self):
        self.u = self.measurements.uncertainty_2sigma.to_numpy()
        self.ln_measured = np.log(self.measurements.delay_s.to_numpy())
        self.width = self.high - self.low
        self.centre, self.half = (self.low + self.high) / 2, self.width / 2
        directions = self.Vt / self.width[None, :]
        step_low, step_high = self.low - self.start, self.high - self.start
        self.box_z_low = np.minimum(directions * step_low, directions * step_high).sum(axis=1)
        self.box_z_high = np.maximum(directions * step_low, directions * step_high).sum(axis=1)
        self.z_low, self.z_high = np.maximum(self.z_low, self.box_z_low), np.minimum(self.z_high, self.box_z_high)

    def z_of(self, p):
        """Return the coordinates z = Vt ((p - start) / width) of a point p."""
        return self.Vt @ ((p - self.start) / self.width)

    def polytope(self, z_low, z_high):
        """Return A and b of the piece {p: A p <= b}: the allowed box and z_low <= z <= z_high."""
        directions = self.Vt / self.width[None, :]
        n = len(self.start)
        A = np.vstack([np.eye(n), -np.eye(n), directions, -directions])
        b = np.concatenate([self.high, -self.low, z_high + directions @ self.start, -(z_low + directions @ self.start)])
        return A, b

    def inside_box(self, p):
        return bool(np.all(p >= self.low - 1e-12) and np.all(p <= self.high + 1e-12))


@dataclass
class Piece:
    """One piece of the region: its z limits, its samples (x, ln tau, status, held-back mask) and its quadratics."""
    z_low: np.ndarray
    z_high: np.ndarray
    seed: int
    x: np.ndarray = None
    held_back: np.ndarray = None
    ln_tau: np.ndarray = None
    status: np.ndarray = None
    c: np.ndarray = None
    b: np.ndarray = None
    A: np.ndarray = None
    held_back_error: np.ndarray = None
    least_miss_point: np.ndarray = None
    least_largest_miss: float = None


def simulate_points(pool, problem, points, needed=None):
    """Simulate the measurements of the problem at each point (active values, points x active) and return ln tau and
    the status code of each simulation (points x measurements). needed (points x measurements) selects the
    simulations; None simulates every measurement at every point. A simulation that is not needed has ln tau nan and
    status -1."""
    full = []
    for p in points:
        point = problem.published.copy()
        point[problem.rows] = p
        full.append(point)
    position = {row: j for j, row in enumerate(problem.measurements.index)}
    if needed is None:
        needed = np.ones((len(full), len(position)), dtype=bool)
    tasks = []
    for k in range(len(full)):
        rows = problem.measurements.index.to_numpy()[needed[k]]
        tasks += [(k, problem.measurements.loc[chunk])
                  for chunk in np.array_split(rows, max(1, min(fit_test.WORKERS, len(rows)))) if len(chunk)]
    ln_tau = np.full((len(full), len(position)), np.nan)
    status = np.full((len(full), len(position)), -1, dtype=int)
    for (k, _), part in zip(tasks, pool.map(fit_test.simulate_rows, [problem.name] * len(tasks),
                                            [full[k] for k, _ in tasks], [rows for _, rows in tasks])):
        for r in part:
            ln_tau[k, position[r["row"]]] = np.log(r["simulated_s"])
            status[k, position[r["row"]]] = surrogate.STATUS_CODES.get(r["status"], 2)
    return ln_tau, status


def widths_along_parameters(problem, z_low, z_high):
    """Return the width of the piece along each parameter (the box around the z limits, cut to the allowed box)."""
    middle = problem.width * (problem.Vt.T @ ((z_low + z_high) / 2))
    spread = problem.width * (np.abs(problem.Vt.T) @ ((z_high - z_low) / 2))
    return (np.minimum(problem.high - problem.start, middle + spread)
            - np.maximum(problem.low - problem.start, middle - spread))


def sample_counts(problem, at_point):
    """Return the number of fitted samples of each measurement (0 outside the group) and the number of held-back
    samples of the piece (module docstring, "How a piece is sampled")."""
    total = surrogate.SAMPLES_PER_TERM * np.array([surrogate.quadratic_terms(int(k)) for k in at_point.sum(axis=1)])
    fitted = np.where(problem.group, total - total // surrogate.HELD_BACK_EVERY, 0)
    return fitted, int(total[problem.group].max()) // surrogate.HELD_BACK_EVERY


def inside(problem, piece, points):
    """Return True for each point (points x active) that lies in the z limits of a piece."""
    z = ((points - problem.start) / problem.width) @ problem.Vt.T
    margin = 1e-9 * np.maximum(piece.z_high - piece.z_low, 1e-12)
    return np.all((z >= piece.z_low - margin) & (z <= piece.z_high + margin), axis=1)


def reused_samples(problem, piece, points, sources):
    """Replace drawn points of a piece by simulated samples of earlier pieces (sources), and return the points, ln tau
    and the status of each point (status -1 where nothing is simulated yet).
    The sources are taken in order. R_m is the part of the piece inside source m and outside the sources before it.
    A drawn point in R_m is uniform in R_m, and so is a sample of source m that lies in R_m. Thus the drawn points in
    R_m, in their order, are replaced by the unused samples of source m in R_m, in their order, as far as these go.
    A sample is used at most once in a piece."""
    points = points.copy()
    ln_tau = np.full((len(points), len(problem.u)), np.nan)
    status = np.full((len(points), len(problem.u)), -1, dtype=int)
    assigned = np.zeros(len(points), dtype=bool)
    for m, source in enumerate(sources):
        drawn = np.flatnonzero(~assigned & inside(problem, source, points))
        assigned[drawn] = True
        stored = problem.centre + problem.half * source.x
        usable = inside(problem, piece, stored)
        for earlier in sources[:m]:
            usable &= ~inside(problem, earlier, stored)
        usable = np.flatnonzero(usable)
        used = min(len(drawn), len(usable))
        points[drawn[:used]] = stored[usable[:used]]
        ln_tau[drawn[:used]], status[drawn[:used]] = source.ln_tau[usable[:used]], source.status[usable[:used]]
    return points, ln_tau, status


def build_piece(pool, problem, piece, sources=()):
    """Sample a piece by hit-and-run, take the samples of earlier pieces where it can, simulate the samples that each measurement of the group still needs, and fit the quadratics (module docstring, "How a piece is sampled"). Return the number of new simulations and the number of simulations taken from the sources."""
    widths = widths_along_parameters(problem, piece.z_low, piece.z_high)
    at_point = np.abs(problem.slopes) * widths[None, :] / problem.u[:, None] > sens.ACTIVE_LIMIT
    fitted, held = sample_counts(problem, at_point)
    longest = int(fitted.max())
    A, b = problem.polytope(piece.z_low, piece.z_high)
    scale = np.maximum(widths, 1e-12) / len(problem.start)
    drawn = np.vstack([surrogate.hit_and_run(A, b, longest, scale, piece.seed),
                       surrogate.hit_and_run(A, b, held, scale, piece.seed + 1) if held else np.empty((0, len(scale)))])
    points, ln_tau, status = reused_samples(problem, piece, drawn, list(sources))
    order = np.arange(len(points))[:, None]
    needed = np.where(order < longest, order < fitted[None, :], problem.group[None, :])
    to_simulate = needed & (status < 0)
    new_ln_tau, new_status = simulate_points(pool, problem, points, to_simulate)
    ln_tau[to_simulate], status[to_simulate] = new_ln_tau[to_simulate], new_status[to_simulate]
    piece.x = (points - problem.centre) / problem.half
    piece.held_back = order[:, 0] >= longest
    piece.ln_tau, piece.status = ln_tau, status
    fit_piece(problem, piece, at_point)
    return int(to_simulate.sum()), int((needed & ~to_simulate).sum())


def fit_piece(problem, piece, at_point=None):
    """Fit the quadratics of a piece from its samples and set its held-back error (ln tau) of each measurement."""
    if at_point is None:
        widths = widths_along_parameters(problem, piece.z_low, piece.z_high)
        at_point = np.abs(problem.slopes) * widths[None, :] / problem.u[:, None] > sens.ACTIVE_LIMIT
    piece.c, piece.b, piece.A, _, piece.held_back_error, _ = surrogate.fit(piece.x, piece.ln_tau, piece.status,
                                                                           piece.held_back, at_point)


def too_large(problem, piece):
    """Return True when a measurement of the group has a held-back error above SPLIT_LIMIT uncertainties, or
    has no surrogate."""
    error = piece.held_back_error[problem.group] / problem.u[problem.group]
    return bool(np.any(~np.isfinite(error)) or np.any(error > SPLIT_LIMIT))


def split(piece, seed):
    """Return the two halves of a piece along its longest direction in z."""
    k = int(np.argmax(piece.z_high - piece.z_low))
    middle = (piece.z_low[k] + piece.z_high[k]) / 2
    first_high, second_low = piece.z_high.copy(), piece.z_low.copy()
    first_high[k], second_low[k] = middle, middle
    return Piece(piece.z_low.copy(), first_high, seed), Piece(second_low, piece.z_high.copy(), seed + 2)


def surrogate_misses(problem, piece, p):
    """Return the surrogate misses (ln tau) of the group and their gradients with respect to p."""
    x = (p - problem.centre) / problem.half
    g = problem.group
    q = piece.c[g] + piece.b[g] @ x + np.einsum("j,ijk,k->i", x, piece.A[g], x)
    gradient = (piece.b[g] + 2 * np.einsum("ijk,k->ij", piece.A[g], x)) / problem.half[None, :]
    return q - problem.ln_measured[g], gradient


def fits_by_surrogate(problem, piece, p):
    miss, _ = surrogate_misses(problem, piece, p)
    return bool(np.all(np.abs(miss) <= problem.u[problem.group] + FEASIBLE_TOLERANCE))


def set_least_miss_point(problem, piece):
    """Find the point of the piece where the largest surrogate |miss| / u of the group is smallest, and keep it and
    this value in the piece. SLSQP minimizes t with -t u <= miss <= t u, from the start point and from the sample
    with the smallest largest |miss| / u."""
    A, b = problem.polytope(piece.z_low, piece.z_high)
    u = problem.u[problem.group]
    n = len(problem.start)

    def largest(p):
        return float(np.max(np.abs(surrogate_misses(problem, piece, p)[0]) / u))

    def bounds_of_t(v, side):
        miss, gradient = surrogate_misses(problem, piece, v[:n])
        return v[n] * u + side * miss, np.hstack([side * gradient, u[:, None]])

    constraints = [{"type": "ineq", "fun": lambda v: bounds_of_t(v, -1)[0], "jac": lambda v: bounds_of_t(v, -1)[1]},
                   {"type": "ineq", "fun": lambda v: bounds_of_t(v, 1)[0], "jac": lambda v: bounds_of_t(v, 1)[1]},
                   {"type": "ineq", "fun": lambda v: b - A @ v[:n], "jac": lambda v: np.hstack([-A, np.zeros((len(b), 1))])}]
    samples = problem.centre + problem.half * piece.x
    starts = [min(samples, key=largest)]
    if np.all(A @ problem.start <= b + 1e-12):
        starts.insert(0, problem.start)
    objective = np.zeros(n + 1)
    objective[n] = 1.0
    best_point, best_value = None, np.inf
    for trial in starts:
        result = minimize(lambda v: v[n], np.append(trial, largest(trial)), jac=lambda v: objective,
                          constraints=constraints, method="SLSQP", options={"ftol": 1e-12, "maxiter": 500})
        p = result.x[:n]
        value = largest(p) if np.all(A @ p <= b + 1e-9) else np.inf
        if value < best_value:
            best_point, best_value = p, value
    piece.least_miss_point, piece.least_largest_miss = best_point, best_value


def piece_end(problem, piece, k, sign, earlier_ends=()):
    """Return the lowest (sign 1) or the highest (sign -1) value of parameter k with every surrogate miss of the
    group inside its uncertainty, in the piece, and a point that fits by the surrogate in the piece (the anchor of
    of the direct check). SLSQP starts at the start point, at the point of least miss, at two samples that fit, and
    at the ends of the last round that lie in the piece (thus a new piece next to an end continues the search from
    it). Each start must fit by the surrogate. Return None when no start gives a feasible result."""
    A, b = problem.polytope(piece.z_low, piece.z_high)
    u = problem.u[problem.group]
    constraints = [{"type": "ineq", "fun": lambda p: u - surrogate_misses(problem, piece, p)[0],
                    "jac": lambda p: -surrogate_misses(problem, piece, p)[1]},
                   {"type": "ineq", "fun": lambda p: u + surrogate_misses(problem, piece, p)[0],
                    "jac": lambda p: surrogate_misses(problem, piece, p)[1]},
                   {"type": "ineq", "fun": lambda p: b - A @ p, "jac": lambda p: -A}]
    samples = problem.centre + problem.half * piece.x
    feasible = [p for p in samples if fits_by_surrogate(problem, piece, p)]
    starts = []
    if np.all(A @ problem.start <= b + 1e-12) and fits_by_surrogate(problem, piece, problem.start):
        starts.append(problem.start)
    if piece.least_miss_point is None:
        set_least_miss_point(problem, piece)
    if fits_by_surrogate(problem, piece, piece.least_miss_point):
        starts.append(piece.least_miss_point)
    if feasible:
        starts.append(min(feasible, key=lambda p: sign * p[k]))
        starts.append(max(feasible, key=lambda p: np.min(problem.u[problem.group]
                                                         - np.abs(surrogate_misses(problem, piece, p)[0]))))
    starts += [p for p in earlier_ends if np.all(A @ p <= b + 1e-9)]
    objective = np.zeros(len(problem.start))
    objective[k] = sign
    best = None
    for trial in starts:
        result = minimize(lambda p: objective @ p, trial, jac=lambda p: objective, constraints=constraints,
                          method="SLSQP", options={"ftol": 1e-12, "maxiter": 500})
        p = result.x
        if np.all(A @ p <= b + 1e-9) and fits_by_surrogate(problem, piece, p):
            if best is None or sign * p[k] < sign * best[0][k]:
                best = (p, trial if fits_by_surrogate(problem, piece, trial) else problem.start)
    return best


def growth_faces(problem, pieces, piece_index, p):
    """Return the faces (direction, side) of a piece that an end p lies on, where no other piece is on the far side
    and the far side is inside the allowed box: there the region must become larger."""
    piece = pieces[piece_index]
    z = problem.z_of(p)
    extent = piece.z_high - piece.z_low
    faces = []
    for k in range(len(z)):
        for side, on_face in ((1, z[k] >= piece.z_high[k] - FACE_TOLERANCE * extent[k]),
                              (-1, z[k] <= piece.z_low[k] + FACE_TOLERANCE * extent[k])):
            if not on_face:
                continue
            beyond = p + side * 1e-6 * max(extent[k], 1e-9) * problem.width * problem.Vt[k]   # moves only z_k
            if not problem.inside_box(beyond):
                continue
            z_beyond = problem.z_of(beyond)
            if any(np.all(z_beyond >= q.z_low - 1e-12) and np.all(z_beyond <= q.z_high + 1e-12)
                   for j, q in enumerate(pieces) if j != piece_index):
                continue
            if (side > 0 and piece.z_high[k] >= problem.box_z_high[k]) or (side < 0 and piece.z_low[k] <= problem.box_z_low[k]):
                continue
            faces.append((k, side))
    return faces


def grown_piece(problem, piece, k, side, seed):
    """Return the new piece next to face (k, side) of a piece, REGION_GROWTH times the width of the first region
    in direction k long, cut to the z range of the allowed box; None when nothing is left inside the box."""
    length = REGION_GROWTH * (problem.z_high[k] - problem.z_low[k])
    z_low, z_high = piece.z_low.copy(), piece.z_high.copy()
    if side > 0:
        z_low[k], z_high[k] = piece.z_high[k], min(piece.z_high[k] + length, problem.box_z_high[k])
    else:
        z_low[k], z_high[k] = max(piece.z_low[k] - length, problem.box_z_low[k]), piece.z_low[k]
    if z_high[k] - z_low[k] <= 1e-9 * length:
        return None
    try:
        _, radius = surrogate.chebyshev_centre(*problem.polytope(z_low, z_high))
    except TypeError:                                   # the linear program has no solution: no interior
        return None
    return Piece(z_low, z_high, seed) if radius > 0 else None


def sources_for(piece, pieces, retired):
    """Return the earlier pieces whose samples a new piece can take: the retired pieces and the other sampled pieces."""
    return list(retired) + [q for q in pieces if q is not piece and q.x is not None]


def region_loop(pool, problem, pieces, save=None, log=print, retired=None):
    """Run the region loop (module docstring, items 1 to 3). Return the pieces, the surrogate end of each parameter
    and side ({(k, sign): (point, piece index, anchor)}), the number of growth rounds and whether the loop finished.
    A piece that is cut into halves goes to retired (a list), thus its samples stay available."""
    retired = [] if retired is None else retired
    growths, seed, earlier = 0, max(p.seed for p in pieces) + 4, []
    while True:
        index = 0
        while index < len(pieces):
            piece = pieces[index]
            if piece.x is None:
                started = time.perf_counter()
                simulated, taken = build_piece(pool, problem, piece, sources_for(piece, pieces, retired))
                log(f"  piece {index}: {len(piece.x)} samples, {simulated} new simulations and {taken} taken from "
                    f"earlier pieces in {time.perf_counter() - started:.0f} s; largest held-back error of the group "
                    f"{np.nanmax(piece.held_back_error[problem.group] / problem.u[problem.group]):.3f} u")
                if save:
                    save(pieces)
            if too_large(problem, piece) and len(pieces) < MOST_PIECES:
                halves = split(piece, seed)
                seed += 4
                retired.append(piece)
                pieces[index:index + 1] = list(halves)
                log(f"  piece {index} is too large for one quadratic; it is cut into two halves")
                continue
            index += 1
        ends = {}
        for k in range(len(problem.start)):
            for sign in (1, -1):
                found = [(piece_end(problem, piece, k, sign, earlier), j) for j, piece in enumerate(pieces)]
                found = [(r[0], j, r[1]) for r, j in found if r is not None]
                if found:
                    ends[(k, sign)] = min(found, key=lambda e: sign * e[0][k])
        earlier = [e[0] for e in ends.values()]
        for j, piece in enumerate(pieces):
            if piece.least_largest_miss > 1:
                log(f"  piece {j}: no point fits by the surrogate; the smallest largest |miss| / u of the group is "
                    f"{piece.least_largest_miss:.4f}")
        to_grow = {}
        for (k, sign), (p, j, _) in ends.items():
            for face in growth_faces(problem, pieces, j, p):
                to_grow[(j, face)] = (k, sign)
        if not to_grow:
            return pieces, ends, growths, True
        if growths >= MOST_GROWTHS:
            log(f"  {len(to_grow)} ends are still on the edge of the region after {growths} growths; the ranges are "
                "not complete")
            return pieces, ends, growths, False
        growths += 1
        for (j, (direction, side)), (k, sign) in to_grow.items():
            new = grown_piece(problem, pieces[j], direction, side, seed)
            seed += 4
            if new is not None:
                pieces.append(new)
                log(f"  growth {growths}: the {'high' if sign < 0 else 'low'} end of parameter {k} is on the edge "
                    f"of piece {j} (direction {direction}, side {'+' if side > 0 else '-'}); new piece {len(pieces) - 1}")


def verified_ends(pool, problem, ends, log=print):
    """Set each end by direct simulation along the line from its anchor through its surrogate end (module
    docstring, item 4). All ends take one step in each round, thus the simulations of a round run together.
    Return {(k, sign): (point, direct misses, direct simulations, fits)}."""
    keys = list(ends)
    g = problem.group

    def fits(ln_tau):
        return np.all(np.abs(ln_tau - problem.ln_measured)[..., g] <= problem.u[g], axis=-1)

    tips = np.array([ends[key][0] for key in keys])
    anchors = np.array([ends[key][2] for key in keys])
    ln_tau, _ = simulate_points(pool, problem, np.vstack([anchors, tips, problem.start[None, :]]))
    ln_anchor, ln_tip, ln_start = ln_tau[:len(keys)], ln_tau[len(keys):2 * len(keys)], ln_tau[-1]
    state, result = {}, {}
    for i, key in enumerate(keys):
        anchor, ln_a = anchors[i], ln_anchor[i]
        too_short = np.max(np.abs(tips[i] - anchor) / problem.width) < END_TOLERANCE   # SLSQP did not move
        if not fits(ln_a) or too_short:
            anchor, ln_a = problem.start, ln_start
        direction = tips[i] - anchor
        if not fits(ln_a):
            log(f"  parameter {key[0]} {'low' if key[1] > 0 else 'high'} end: neither the anchor nor the start "
                "point fits in direct simulation; no verified end")
            result[key] = (tips[i], ln_tip[i] - problem.ln_measured, 2, False)
            continue
        with np.errstate(divide="ignore", invalid="ignore"):
            to_limit = np.where(direction > 0, (problem.high - anchor) / direction,
                                np.where(direction < 0, (problem.low - anchor) / direction, np.inf))
        tip_fits = bool(fits(ln_tip[i]))
        state[key] = {"anchor": anchor, "direction": direction, "s_max": max(1.0, float(np.min(to_limit))),
                      "inside": 1.0 if tip_fits else 0.0, "outside": None if tip_fits else 1.0,
                      "ln_inside": ln_tip[i] if tip_fits else ln_a, "outward": 0, "bisections": 0, "simulations": 2}

    def next_s(st):
        if st["outside"] is None:
            if st["inside"] >= st["s_max"] or st["outward"] >= MOST_OUTWARD_STEPS:
                return None
            return min(1.0 + OUTWARD_FIRST * 2 ** st["outward"], st["s_max"])
        interval = np.abs((st["outside"] - st["inside"]) * st["direction"]) / problem.width
        if np.max(interval) <= END_TOLERANCE or st["bisections"] >= MOST_BISECTIONS:
            return None
        return (st["inside"] + st["outside"]) / 2

    while True:
        trials = {key: next_s(st) for key, st in state.items()}
        trials = {key: s for key, s in trials.items() if s is not None}
        if not trials:
            break
        order = list(trials)
        points = np.array([state[key]["anchor"] + trials[key] * state[key]["direction"] for key in order])
        ln_tau, _ = simulate_points(pool, problem, points)
        for key, ln in zip(order, ln_tau):
            st, s = state[key], trials[key]
            st["simulations"] += 1
            if st["outside"] is None:
                st["outward"] += 1
            else:
                st["bisections"] += 1
            if fits(ln):
                st["inside"], st["ln_inside"] = s, ln
            else:
                st["outside"] = s
    for key, st in state.items():
        p = st["anchor"] + st["inside"] * st["direction"]
        if st["outside"] is None:
            note = "the line reaches the allowed box" if st["inside"] >= st["s_max"] else \
                f"still fits after {MOST_OUTWARD_STEPS} outward steps"
        else:
            note = f"{'inward' if st['inside'] < 1 else 'outward'} from the surrogate end, at {st['inside']:.3f} of the line"
        log(f"  parameter {key[0]} {'low' if key[1] > 0 else 'high'} end: {st['simulations']} direct simulations; {note}")
        result[key] = (p, st["ln_inside"] - problem.ln_measured, st["simulations"], True)
    return result


def at_allowed_limit(problem, p, k):
    """Return the other active parameters (positions) within AT_LIMIT_FRACTION of an end of their allowed range."""
    near = (p - problem.low <= AT_LIMIT_FRACTION * problem.width) | (problem.high - p <= AT_LIMIT_FRACTION * problem.width)
    return [j for j in np.flatnonzero(near) if j != k]


def ranges(pool, problem, pieces, save=None, log=print, retired=None):
    """Run the region loop and the direct checks. Return the pieces, the verified ends, the number of growths and
    whether the loop finished."""
    pieces, ends, growths, finished = region_loop(pool, problem, pieces, save, log, retired)
    return pieces, verified_ends(pool, problem, ends, log), growths, finished


def save_pieces(path, pieces, retired=()):
    """Write the pieces and the retired pieces (with the prefix "retired_") to one file."""
    arrays = {}
    for prefix, group in (("", pieces), ("retired_", retired)):
        for j, piece in enumerate(group):
            for name in ("z_low", "z_high", "x", "held_back", "ln_tau", "status"):
                if getattr(piece, name) is not None:
                    arrays[f"{prefix}{j}_{name}"] = getattr(piece, name)
            arrays[f"{prefix}{j}_seed"] = np.array(piece.seed)
    np.savez_compressed(path, count=len(pieces), retired_count=len(retired), **arrays)


def load_retired(path):
    """Return the retired pieces of a pieces file (none in a file of the earlier form), not fitted."""
    data = np.load(path)
    retired = []
    for j in range(int(data["retired_count"]) if "retired_count" in data else 0):
        retired.append(Piece(data[f"retired_{j}_z_low"], data[f"retired_{j}_z_high"], int(data[f"retired_{j}_seed"]),
                             x=data[f"retired_{j}_x"], held_back=data[f"retired_{j}_held_back"],
                             ln_tau=data[f"retired_{j}_ln_tau"], status=data[f"retired_{j}_status"]))
    return retired


def load_pieces(path, problem):
    data = np.load(path)
    pieces = []
    for j in range(int(data["count"])):
        piece = Piece(data[f"{j}_z_low"], data[f"{j}_z_high"], int(data[f"{j}_seed"]))
        if f"{j}_x" in data:
            piece.x, piece.held_back = data[f"{j}_x"], data[f"{j}_held_back"]
            piece.ln_tau, piece.status = data[f"{j}_ln_tau"], data[f"{j}_status"]
            fit_piece(problem, piece)
        pieces.append(piece)
    return pieces


def first_piece_from_step_8b(problem, surrogates_dir):
    """Return the first piece with the samples of step 8b (same region, same samples), refitted for the group."""
    stem = core.core_file(problem.name).stem
    samples, fitted = np.load(surrogates_dir / f"{stem}_samples.npz"), np.load(surrogates_dir / f"{stem}_surrogates.npz")
    done = (samples["status"] >= 0).all(axis=1)
    count = len(samples["x"])
    piece = Piece(fitted["z_low"], fitted["z_high"], surrogate.SEED, x=samples["x"][done],
                  held_back=(np.arange(count) >= count - count // surrogate.HELD_BACK_EVERY)[done],
                  ln_tau=samples["ln_tau"][done], status=samples["status"][done])
    fit_piece(problem, piece)
    return piece


def problem_of(name, parameters, measurements, region_dir):
    """Return the problem of a mechanism and its own group of step 8a."""
    ridge = np.load(region_dir / f"ridge_{core.core_file(name).stem}.npz")
    groups = pd.read_csv(region_dir / "group.csv", index_col="row")
    rows = ridge["parameter_rows"]
    data = np.load(sens.OUT / f"{core.core_file(name).stem}.npz")
    position = {row: j for j, row in enumerate(data["parameter_rows"])}
    slopes = np.nan_to_num(data["central"][[position[row] for row in rows]]).T
    return Problem(name, rows, parameters.loc[parameters[name].notna(), name].copy(), ridge["allowed_low"],
                   ridge["allowed_high"], measurements, groups[f"in_group {name}"].to_numpy(bool), ridge["start"],
                   slopes, ridge["Vt"], ridge["z_low"], ridge["z_high"])


def table_of(problem, parameters, verified, finished):
    rows = []
    for k, row in enumerate(problem.rows):
        entry = {"parameter_row": row, "key": parameters.key[row], "kind": parameters.kind[row],
                 "anchor_K": parameters.anchor_K[row], "published": problem.published[row],
                 "start": problem.start[k], "allowed_low": problem.low[k], "allowed_high": problem.high[k],
                 "complete": finished}
        for sign, side in ((1, "low"), (-1, "high")):
            if (k, sign) not in verified:
                entry[side] = np.nan
                continue
            p, miss, simulations, fits = verified[(k, sign)]
            entry.update({side: p[k], f"{side}_direct_simulations": simulations, f"{side}_fits": fits,
                          f"{side}_others_at_allowed_limit": " ".join(str(problem.rows[j])
                                                                      for j in at_allowed_limit(problem, p, k))})
        # the factor between the highest and the lowest value of k (or of the ratio of two k0); F_cent is no logarithm
        logarithm = str(parameters.kind[row]).startswith("ln ")
        entry["factor"] = np.exp(entry["high"] - entry["low"]) if logarithm else np.nan
        rows.append(entry)
    return pd.DataFrame(rows)


def main(names, region_dir, surrogates_dir, out):
    out.mkdir(parents=True, exist_ok=True)
    parameters = pd.read_csv(space.OUT / "parameters.csv")
    measurements = pd.read_csv(core.MEASUREMENTS)
    with ProcessPoolExecutor(max_workers=fit_test.WORKERS) as pool:
        for name in names:
            stem = core.core_file(name).stem
            problem = problem_of(name, parameters, measurements, region_dir)
            path = out / f"{stem}_pieces.npz"
            pieces = load_pieces(path, problem) if path.exists() else [first_piece_from_step_8b(problem, surrogates_dir)]
            retired = load_retired(path) if path.exists() else []
            print(f"{name}: {len(problem.rows)} active parameters, {int(problem.group.sum())} measurements in the group",
                  flush=True)
            pieces, verified, growths, finished = ranges(pool, problem, pieces, lambda p: save_pieces(path, p, retired),
                                                         lambda text: print(f"{name}:{text}", flush=True), retired)
            save_pieces(path, pieces, retired)
            table_of(problem, parameters, verified, finished).to_csv(out / f"{stem}_ranges.csv", index=False,
                                                                    float_format=core.FULL_PRECISION)
            keys = sorted(verified)
            np.savez(out / f"{stem}_ends.npz", parameter=np.array([k for k, _ in keys]),
                     side=np.array([s for _, s in keys]), point=np.array([verified[k][0] for k in keys]),
                     direct_miss=np.array([verified[k][1] for k in keys]), group=problem.group)
            print(f"{name}: {len(pieces)} pieces after {growths} growths; the loop "
                  f"{'finished' if finished else 'did not finish'}; ends that fit in direct simulation: "
                  f"{sum(v[3] for v in verified.values())} of {len(verified)}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("mechanisms", nargs="*", default=list(core.MECHANISMS))
    parser.add_argument("--region", type=lambda path: core.HERE / path, default=start_point.OUT)
    parser.add_argument("--surrogates", type=lambda path: core.HERE / path, default=surrogate.OUT)
    parser.add_argument("--out", type=lambda path: core.HERE / path, default=OUT)
    arguments = parser.parse_args()
    main(arguments.mechanisms, arguments.region, arguments.surrogates, arguments.out)
