"""Step 10 finds the proven range of each active parameter: an outer bound of its range in the final region of step 9.

In each piece of the region, the uncertainty u of each measurement of the group is made wider by epsilon. At first,
epsilon is the largest held-back error of its quadratic in that piece. A point fits with the wider uncertainties when every quadratic q of
the group gives |q - ln tau_meas| <= u + epsilon. If the surrogate error at each point of the piece is not more
than epsilon, then each point that fits in direct simulation also fits with the wider uncertainties. Thus a bound on
the points that fit with the wider uncertainties is also a bound on the points that fit in direct simulation.

The step finds this bound with a convex relaxation. The variables are w (the coordinates of the piece, -1 <= w <= 1
along each direction z of region.ridge_region) and a symmetric matrix W in place of w w^T. The relaxation keeps
these conditions:
- the matrix [[1, w^T], [w, W]] is positive semidefinite;
- each quadratic is linear in w and W, and it must stay inside the wider uncertainty;
- each linear condition of the piece (the allowed box and the z limits) holds, and so does the product of each two
  linear conditions (g_i - G_i w)(g_j - G_j w) >= 0, written with W.
Each point of the piece that fits gives a feasible w and W (W = w w^T). Thus the lowest value of a parameter over
the relaxation is at or below its lowest value over the points that fit. This is the Shor relaxation; its dual is
the S-procedure of Bound-to-Bound Data Collaboration (B2BDC), with multipliers for the products of the linear
conditions. cvxpy solves it with Clarabel, and with SCS when Clarabel fails. Each bound moves outward by SOLVER_MARGIN
of the allowed width, because the solver meets the conditions only to its tolerance.

The held-back samples can miss the largest error. Thus the step checks epsilon where it sets the range: direct
simulation at the point of the relaxation at each bound gives the surrogate error there. Where this error is more
than epsilon, epsilon of that measurement in that piece becomes EPSILON_MARGIN times this error, and the bounds of
the piece are found again. Without the margin, the loop ends slowly: the new bound moves a little, and its error is
again 1.00 to 1.09 times epsilon (hand-worked example). EPSILON_MARGIN is our choice, not a measured value. This repeats until no error at a bound is more than epsilon (at most MOST_CORRECTIONS rounds).

The proven range goes from the lowest to the highest bound over the pieces. A piece where the relaxation has no
solution contains no point that fits. The statement holds only inside the region. Thus the step also tests each face
of the region that is inside the allowed box and that no other piece covers: a relaxation with the condition that
the point is on the face must have no solution. When faces of a piece fail, one larger piece replaces it: along each
direction with a failed face, the piece becomes ENLARGE_FACTOR times wider, and the new part goes to the failed faces
(to each half when both faces fail), cut to the allowed box. The larger piece is sampled and fitted. When its
held-back error is more than vr.SPLIT_LIMIT, it is cut into halves (the rule of step 9). The larger piece and its
halves are sampled by the rules of step 9 (verified_ranges, "How a piece is sampled"): they take the samples of the
piece that they replace, which lies inside them, and of the other pieces, and only the group is simulated. Then the
step runs again
(at most MOST_GROWTHS times). Why one larger piece and not a new piece next to each failed face: in the laptop test
(GRI-Mech 3.0), 19 of 20 faces failed, because the region of step 8a is a little too small (on 11 faces, the
smallest largest |miss| / u by the surrogate was 1.005 to 1.04). A new piece for each face needs 19 samplings; one
larger piece needs one.

The proven range has two conditions. First, epsilon is the largest error at the held-back samples and at the bounds,
not a sure bound on the surrogate error at every point. Second, the proof does not exclude a separate set of points
that fit at a different place in the allowed box.

Run verified_ranges.py first. This step writes, for each mechanism, <out>/<mechanism>_proven.csv (one row per active
parameter, with the verified range of step 9 beside the proven range), <out>/<mechanism>_bounds.npz (the point of
the relaxation at each bound) and <out>/<mechanism>_pieces.npz (the pieces, with the pieces that this step adds, and
the retired pieces). A new run starts from this file; its retired pieces and the pieces of step 9 give their samples
to the new pieces.

When faces still fail after the last growth, the range is not proven: points that fit can be outside the region. The
step then writes <out>/<mechanism>_failed_faces.csv (one row per failed face, with the parameters that change most
along its direction): the region must grow at these faces. In <out>/<mechanism>_proven.csv, at_failed_face names
the failed faces on which an end lies. At such an end, the region stops the bound, not the data. With
--most-growths 0, the step does not grow the region: it gives the bounds and the face tests of the region as it is.
usage (from k_ranges): python -m standard.proven_ranges [MECHANISM ...] [--region DIR] [--verified DIR] [--out DIR] [--most-growths N]
       defaults: every mechanism, results/start_point, results/verified_ranges, results/proven_ranges, MOST_GROWTHS
       test:     python -m standard.proven_ranges --region results/start_point_test --verified results/verified_ranges_test
                 --out results/proven_ranges_test
"""
import argparse
import itertools
import time
import warnings
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass

import cvxpy as cp
import numpy as np
import pandas as pd

from minimal import core
from minimal import fit_test
from minimal import parameter_space as space
from standard import region
from standard import start_point
from standard import verified_ranges as vr

OUT = core.RESULTS / "proven_ranges"
SOLVER_MARGIN = 1e-6                    # each bound moves outward by this fraction of the allowed width
MOST_GROWTHS = vr.MOST_GROWTHS
MOST_CORRECTIONS = 5                    # rounds that raise epsilon to the error found at the bounds
EPSILON_MARGIN = 1.2                    # a raised epsilon is this factor times the error found at a bound
ENLARGE_FACTOR = 1.5                    # along a direction with a failed face, the piece becomes this factor wider
COVER_TOLERANCE = 1e-9                  # two z limits are the same when they differ by less than this
FACE_TOLERANCE = 1e-4                   # a bound lies on a face when its w is this close to the side (w in -1..1)
OPTIMAL = ("optimal", "optimal_inaccurate")


@dataclass
class LocalForm:
    """The quadratics of the group in a piece, in the coordinates w of the piece, each divided by its wider
    uncertainty (the point fits when -1 <= c + b w + w^T A w <= 1), the linear conditions G w <= g of the piece,
    and the map p = p0 + P w to the parameters."""
    c: np.ndarray
    b: np.ndarray
    A: np.ndarray
    G: np.ndarray
    g: np.ndarray
    p0: np.ndarray
    P: np.ndarray


def local_form(problem, piece, epsilon):
    """Return the LocalForm of a piece with the wider uncertainties u + epsilon of the group (epsilon in ln tau, one
    value for each measurement of the group)."""
    group = problem.group
    if not np.all(np.isfinite(epsilon)):
        raise ValueError(f"{problem.name}: a measurement of the group has no held-back error in a piece")
    z_middle = (piece.z_low + piece.z_high) / 2
    z_half = np.maximum((piece.z_high - piece.z_low) / 2, 1e-12)
    P = problem.width[:, None] * problem.Vt.T * z_half[None, :]          # dp / dw
    p0 = problem.start + problem.width * (problem.Vt.T @ z_middle)
    T, x0 = P / problem.half[:, None], (p0 - problem.centre) / problem.half   # x = x0 + T w
    A_x, b_x, c_x = piece.A[group], piece.b[group], piece.c[group]
    A_x0 = np.einsum("ijk,k->ij", A_x, x0)
    wider = problem.u[group] + epsilon
    c = (c_x + b_x @ x0 + A_x0 @ x0 - problem.ln_measured[group]) / wider
    b = ((b_x + 2 * A_x0) @ T) / wider[:, None]
    A = np.einsum("ji,mjk,kl->mil", T, A_x, T) / wider[:, None, None]
    n = len(problem.start)
    G = np.vstack([np.eye(n), -np.eye(n), P, -P])
    g = np.concatenate([np.ones(n), np.ones(n), problem.high - p0, p0 - problem.low])
    scale = np.linalg.norm(G, axis=1)
    return LocalForm(c, b, A, G / scale[:, None], g / scale, p0, P)


def relaxation(form, objective, extra=lambda w: []):
    """Return the cvxpy problem of the relaxation that minimizes objective @ w (a Parameter or a constant), with the
    extra conditions that the function extra gives for w, and its variable w."""
    n, m = form.A.shape[1], len(form.g)
    w = cp.Variable(n)
    W = cp.Variable((n, n), symmetric=True)
    moment = cp.bmat([[np.ones((1, 1)), cp.reshape(w, (1, n), order="F")], [cp.reshape(w, (n, 1), order="F"), W]])
    quadratic = form.c + form.b @ w + form.A.reshape(len(form.c), n * n, order="F") @ cp.vec(W, order="F")
    G_w = cp.reshape(form.G @ w, (m, 1), order="F")
    g_column = form.g[:, None]
    products = g_column @ g_column.T - G_w @ g_column.T - g_column @ G_w.T + form.G @ W @ form.G.T
    constraints = [moment >> 0, quadratic <= 1, quadratic >= -1, form.G @ w <= form.g, products >= 0, *extra(w)]
    return cp.Problem(cp.Minimize(objective @ w), constraints), w


def solve(program):
    """Solve with Clarabel, then with SCS. Return the status of the last solver."""
    try:
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", message="Solution may be inaccurate")
            program.solve(solver=cp.CLARABEL, verbose=False)
        if program.status in OPTIMAL or program.status == "infeasible":
            return program.status
    except cp.error.SolverError:
        pass
    for eps in (1e-6, 1e-4):
        try:
            program.solve(solver=cp.SCS, verbose=False, eps=eps, max_iters=100000)
            if program.status in OPTIMAL or program.status == "infeasible":
                return program.status
        except cp.error.SolverError:
            pass
    return program.status


def piece_bounds(problem, form):
    """Return {(k, sign): (bound, point, status)} of each active parameter in a piece: sign 1 is the lowest value,
    sign -1 the highest. A bound is None when the relaxation has no solution."""
    n = len(problem.start)
    direction = cp.Parameter(n)
    program, w = relaxation(form, direction, extra=lambda w: [])
    result = {}
    for k in range(n):
        for sign in (1, -1):
            direction.value = sign * form.P[k]
            status = solve(program)
            if status in OPTIMAL:
                point = form.p0 + form.P @ w.value
                bound = point[k] - sign * SOLVER_MARGIN * problem.width[k]
                result[(k, sign)] = (bound, point, status)
            else:
                result[(k, sign)] = (None, None, status)
    return result


def covered(problem, pieces, j, k, side):
    """Return True when other pieces cover the face (k, side) of piece j: the cells that the z limits of the
    neighbours make on the face each lie inside a neighbour. A neighbour contains the face in direction k and goes
    past it on the outer side: it starts at the face or before it (the pieces can overlap after a piece becomes
    larger). Thus a covered face is inside the region, and only the faces on the outer edge of the region need a
    test."""
    piece = pieces[j]
    face = piece.z_high[k] if side > 0 else piece.z_low[k]
    others = [d for d in range(len(piece.z_low)) if d != k]

    def past_the_face(q):
        if side > 0:
            return q.z_low[k] <= face + COVER_TOLERANCE and q.z_high[k] > face + COVER_TOLERANCE
        return q.z_high[k] >= face - COVER_TOLERANCE and q.z_low[k] < face - COVER_TOLERANCE

    neighbours = [q for i, q in enumerate(pieces) if i != j and past_the_face(q) and
                  all(q.z_low[d] < piece.z_high[d] - COVER_TOLERANCE and q.z_high[d] > piece.z_low[d] + COVER_TOLERANCE
                      for d in others)]
    if not neighbours:
        return False
    cuts = []
    for d in others:
        values = {piece.z_low[d], piece.z_high[d]}
        values |= {v for q in neighbours for v in (q.z_low[d], q.z_high[d]) if piece.z_low[d] < v < piece.z_high[d]}
        values = np.array(sorted(values))
        cuts.append((values[:-1] + values[1:]) / 2)
    for centre in itertools.product(*cuts):
        point = dict(zip(others, centre))
        if not any(all(q.z_low[d] <= point[d] <= q.z_high[d] for d in others) for q in neighbours):
            return False
    return True


def faces_to_test(problem, pieces):
    """Return the faces (piece, direction, side) of the region that are inside the allowed box and that no other
    piece covers."""
    faces = []
    for j, piece in enumerate(pieces):
        for k in range(len(problem.start)):
            for side in (1, -1):
                if side > 0 and piece.z_high[k] >= problem.box_z_high[k] - COVER_TOLERANCE:
                    continue
                if side < 0 and piece.z_low[k] <= problem.box_z_low[k] + COVER_TOLERANCE:
                    continue
                if not covered(problem, pieces, j, k, side):
                    faces.append((j, k, side))
    return faces


def face_passes(form, k, side):
    """Return True when the relaxation with the point on face (k, side) of the piece has no solution, and the status."""
    program, _ = relaxation(form, np.zeros(form.A.shape[1]), extra=lambda w: [w[k] == side])
    status = solve(program)
    return status == "infeasible", status


def errors_at(pool, problem, pieces, located):
    """Return the surrogate error (ln tau) of each measurement of the group at each point of located, a list of
    (piece index, point): the quadratic of the piece against direct simulation."""
    group = problem.group
    ln_tau, _ = vr.simulate_points(pool, problem, np.array([p for _, p in located]),
                                   np.repeat(group[None, :], len(located), axis=0))
    errors = []
    for (j, p), ln in zip(located, ln_tau):
        miss, _ = vr.surrogate_misses(problem, pieces[j], p)
        errors.append(np.abs(miss + problem.ln_measured[group] - ln[group]))
    return errors


def corrected_bounds(pool, problem, pieces, epsilon, log=print):
    """Find the bounds of each piece and raise epsilon to the surrogate error at the bounds until no error at a bound
    is more than epsilon (module docstring). Change epsilon in place. Return the bounds of each piece, the number of
    rounds and True when the condition holds at every bound."""
    bounds, changed = [None] * len(pieces), set(range(len(pieces)))
    for round_number in range(1, MOST_CORRECTIONS + 1):
        for j in sorted(changed):
            bounds[j] = piece_bounds(problem, local_form(problem, pieces[j], epsilon[j]))
        located = [(j, point) for j in sorted(changed) for _, point, _ in bounds[j].values() if point is not None]
        if not located:
            return bounds, round_number, True
        raised, worst = set(), 0.0
        for (j, _), error in zip(located, errors_at(pool, problem, pieces, located)):
            worst = max(worst, float(np.max(error / epsilon[j])))
            if np.any(error > epsilon[j]):
                epsilon[j] = np.maximum(epsilon[j], EPSILON_MARGIN * error)
                raised.add(j)
        log(f"  round {round_number}: {len(located)} bounds simulated; largest surrogate error at a bound "
            f"{worst:.2f} of epsilon; epsilon raised in {len(raised)} pieces")
        if not raised:
            return bounds, round_number, True
        changed = raised
    for j in sorted(changed):
        bounds[j] = piece_bounds(problem, local_form(problem, pieces[j], epsilon[j]))
    return bounds, MOST_CORRECTIONS, False


def enlarged_piece(problem, piece, failed_faces, seed):
    """Return the piece made ENLARGE_FACTOR times wider along each direction of failed_faces (a list of (direction,
    side)); the new part goes to the failed faces, to each half when both faces of a direction fail. The piece is cut
    to the z range of the allowed box. Return None when the piece cannot become larger."""
    z_low, z_high = piece.z_low.copy(), piece.z_high.copy()
    directions = {}
    for k, side in failed_faces:
        directions.setdefault(k, set()).add(side)
    for k, sides in directions.items():
        extra = (ENLARGE_FACTOR - 1) * (piece.z_high[k] - piece.z_low[k]) / len(sides)
        if 1 in sides:
            z_high[k] = min(z_high[k] + extra, problem.box_z_high[k])
        if -1 in sides:
            z_low[k] = max(z_low[k] - extra, problem.box_z_low[k])
    if np.allclose(z_low, piece.z_low) and np.allclose(z_high, piece.z_high):
        return None
    return vr.Piece(z_low, z_high, seed)


def built_pieces(pool, problem, piece, other_pieces, seed, retired):
    """Sample and fit a piece. While a piece has a held-back error above vr.SPLIT_LIMIT, cut it into halves and
    sample and fit each half (at most vr.MOST_PIECES pieces with the other_pieces, a list). A piece that is cut goes to
    retired. Each piece takes the samples of the retired pieces and of the other pieces. Return the pieces, the number
    of new simulations and the number of simulations taken from earlier pieces."""
    waiting, done, simulated, taken = [piece], [], 0, 0
    while waiting:
        current = waiting.pop()
        new, reused = vr.build_piece(pool, problem, current, list(retired) + other_pieces + done)
        simulated, taken = simulated + new, taken + reused
        if vr.too_large(problem, current) and len(other_pieces) + len(done) + len(waiting) + 2 <= vr.MOST_PIECES:
            waiting += list(vr.split(current, seed))
            seed += 4
            retired.append(current)
            continue
        done.append(current)
    return done, simulated, taken


def proven(pool, problem, pieces, save=None, log=print, retired=None, most_growths=MOST_GROWTHS):
    """Run the bounds with the correction of epsilon and the face tests; grow the region where a face fails, at most
    most_growths times (0: no growth, thus the bounds and the face tests of the region as it is). Return the pieces,
    the proven ends {(k, sign): (bound, point, piece index, status)}, the faces that failed in the last round, the
    number of growths, the solver statuses that were not optimal, epsilon of each piece (ln tau, group) and True when
    the condition on epsilon holds at every bound. A replaced piece goes to retired (a list)."""
    retired = [] if retired is None else retired
    growths, seed = 0, max(p.seed for p in pieces) + 4
    epsilon = []
    while True:
        epsilon += [p.held_back_error[problem.group].copy() for p in pieces[len(epsilon):]]
        started = time.perf_counter()
        bounds, rounds, condition_holds = corrected_bounds(pool, problem, pieces, epsilon, log)
        log(f"  bounds of {len(pieces)} pieces in {time.perf_counter() - started:.0f} s, {rounds} rounds; condition "
            f"{'holds' if condition_holds else 'does NOT hold'} at every bound")
        ends, not_optimal = {}, []
        for j, piece_result in enumerate(bounds):
            for key, (bound, point, status) in piece_result.items():
                if bound is None:
                    if status != "infeasible":
                        not_optimal.append((j, key, status))
                    continue
                k, sign = key
                if key not in ends or sign * bound < sign * ends[key][0]:
                    ends[key] = (bound, point, j, status)
        failed, faces = [], faces_to_test(problem, pieces)
        for j, k, side in faces:
            passes, status = face_passes(local_form(problem, pieces[j], epsilon[j]), k, side)
            if not passes:
                failed.append((j, k, side, status))
        log(f"  {len(faces)} faces tested; {len(failed)} fail")
        if not failed or growths >= most_growths:
            return pieces, ends, failed, growths, not_optimal, epsilon, condition_holds
        growths += 1
        by_piece = {}
        for j, k, side, _ in failed:
            by_piece.setdefault(j, []).append((k, side))
        for j in sorted(by_piece, reverse=True):              # from the end, thus the indices of the others stay
            larger = enlarged_piece(problem, pieces[j], by_piece[j], seed)
            seed += 4
            if larger is None:
                continue
            started = time.perf_counter()
            retired.append(pieces[j])
            others = pieces[:j] + pieces[j + 1:]
            new_pieces, simulated, taken = built_pieces(pool, problem, larger, others, seed, retired)
            seed += 4 * len(new_pieces)
            pieces[j:j + 1] = new_pieces
            epsilon[j:j + 1] = [p.held_back_error[problem.group].copy() for p in new_pieces]
            faces_text = " ".join(f"{k}{'+' if side > 0 else '-'}" for k, side in sorted(by_piece[j]))
            largest = max(np.nanmax(p.held_back_error[problem.group] / problem.u[problem.group]) for p in new_pieces)
            log(f"  growth {growths}: faces {faces_text} of piece {j} fail; a larger piece replaces it "
                f"({len(new_pieces)} piece(s) after the split rule) in {time.perf_counter() - started:.0f} s, with "
                f"{simulated} new simulations and {taken} taken from earlier pieces; largest held-back error of the "
                f"group {largest:.3f} u")
            if save:
                save(pieces)


def distinct(retired, pieces):
    """Return the retired pieces without repeats and without the pieces that are still in the region (the same seed and
    z limits), thus no sample is offered twice to a new piece."""
    seen, kept = {(p.seed, p.z_low.tobytes(), p.z_high.tobytes()) for p in pieces}, []
    for piece in retired:
        key = (piece.seed, piece.z_low.tobytes(), piece.z_high.tobytes())
        if key not in seen:
            seen.add(key)
            kept.append(piece)
    return kept


def faces_at(problem, piece, point, faces, tolerance=FACE_TOLERANCE):
    """Return the faces of the list (direction, side) of the piece on which the point lies: its coordinate w along
    the direction is within tolerance of the side (w = (z - middle) / half, -1 <= w <= 1 in the piece)."""
    z = problem.Vt @ ((np.asarray(point) - problem.start) / problem.width)
    w = (z - (piece.z_low + piece.z_high) / 2) / np.maximum((piece.z_high - piece.z_low) / 2, 1e-12)
    return [(k, side) for k, side in faces if abs(w[k] - side) <= tolerance]


def face_text(k, side):
    """Return the name of a face: the direction and + or -."""
    return f"{k}{'+' if side > 0 else '-'}"


def faces_table(problem, parameters, pieces, failed):
    """Return one row per failed face: the piece, the direction and the side, the status of its relaxation, the z
    limits of the piece in that direction, and the three active parameters that change most along the direction
    (their share of the direction, in allowed widths). The region must grow at these faces."""
    rows = []
    for j, k, side, status in failed:
        share = np.abs(problem.Vt[k]) / np.sum(np.abs(problem.Vt[k]))
        top = np.argsort(share)[::-1][:3]
        rows.append({"piece": j, "direction": k, "side": "+" if side > 0 else "-", "status": status,
                     "z_low": pieces[j].z_low[k], "z_high": pieces[j].z_high[k],
                     "allowed_z_low": problem.box_z_low[k], "allowed_z_high": problem.box_z_high[k],
                     "parameters_most_along_direction": "; ".join(
                         f"{parameters.kind[problem.rows[i]]} {parameters.key[problem.rows[i]]} ({share[i]:.2f})"
                         for i in top)})
    return pd.DataFrame(rows)


def table_of(problem, parameters, verified_table, ends, failed, growths, not_optimal, pieces, epsilon,
             condition_holds):
    """Return one row per active parameter: the verified range of step 9, the proven range, their factors and the
    conditions of the proof. For each end, at_failed_face names the failed faces of its piece on which the bound
    lies: there the region, not the data, stops the bound, and the region must grow at that face."""
    failed_of = {}
    for j, k, side, _ in failed:
        failed_of.setdefault(j, []).append((k, side))
    held_back = max(np.nanmax(p.held_back_error[problem.group] / problem.u[problem.group]) for p in pieces)
    corrected = max(np.max(e / problem.u[problem.group]) for e in epsilon)
    rows = []
    for k, row in enumerate(problem.rows):
        logarithm = str(parameters.kind[row]).startswith("ln ")
        entry = {"parameter_row": row, "key": parameters.key[row], "kind": parameters.kind[row],
                 "anchor_K": parameters.anchor_K[row], "allowed_low": problem.low[k], "allowed_high": problem.high[k]}
        if verified_table is not None:
            own = verified_table.set_index("parameter_row").loc[row]
            entry.update({"verified_low": own.low, "verified_high": own.high})
        for sign, side in ((1, "low"), (-1, "high")):
            bound, point, j, status = ends.get((k, sign), (np.nan, None, -1, "none"))
            on = [] if point is None else faces_at(problem, pieces[j], point, failed_of.get(j, []))
            entry.update({f"proven_{side}": bound, f"proven_{side}_piece": j, f"proven_{side}_status": status,
                          f"proven_{side}_at_failed_face": " ".join(face_text(*f) for f in on)})
        if logarithm:
            entry["proven_factor"] = np.exp(entry["proven_high"] - entry["proven_low"])
            if verified_table is not None:
                entry["verified_factor"] = np.exp(entry["verified_high"] - entry["verified_low"])
        entry.update({"pieces": len(pieces), "growths": growths, "faces_failed": len(failed),
                      "solves_not_optimal": len(not_optimal), "largest_held_back_error_u": held_back,
                      "largest_epsilon_u": corrected, "condition_holds_at_bounds": condition_holds,
                      "proven": not failed and not not_optimal and condition_holds})
        rows.append(entry)
    return pd.DataFrame(rows)


def main(names, region_dir, verified_dir, out, most_growths=MOST_GROWTHS):
    out.mkdir(parents=True, exist_ok=True)
    parameters = pd.read_csv(space.OUT / "parameters.csv")
    measurements = pd.read_csv(core.MEASUREMENTS)
    with ProcessPoolExecutor(max_workers=fit_test.WORKERS) as pool:
        for name in names:
            stem = core.core_file(name).stem
            problem = vr.problem_of(name, parameters, measurements, region_dir)
            path, verified_pieces = out / f"{stem}_pieces.npz", verified_dir / f"{stem}_pieces.npz"
            pieces = vr.load_pieces(path if path.exists() else verified_pieces, problem)
            retired = distinct(vr.load_retired(verified_pieces) + (vr.load_retired(path) if path.exists() else [])
                               + (vr.load_pieces(verified_pieces, problem) if path.exists() else []), pieces)
            print(f"{name}: {len(problem.rows)} active parameters, {int(problem.group.sum())} measurements in the "
                  f"group, {len(pieces)} pieces", flush=True)
            pieces, ends, failed, growths, not_optimal, epsilon, condition_holds = proven(pool, problem, pieces,
                                                                lambda p: vr.save_pieces(path, p, retired),
                                                                lambda text: print(f"{name}:{text}", flush=True),
                                                                retired, most_growths)
            vr.save_pieces(path, pieces, retired)
            verified_path = verified_dir / f"{stem}_ranges.csv"
            verified_table = pd.read_csv(verified_path) if verified_path.exists() else None
            table = table_of(problem, parameters, verified_table, ends, failed, growths, not_optimal, pieces,
                             epsilon, condition_holds)
            table.to_csv(out / f"{stem}_proven.csv", index=False, float_format=core.FULL_PRECISION)
            faces_table(problem, parameters, pieces, failed).to_csv(out / f"{stem}_failed_faces.csv", index=False,
                                                                    float_format=core.FULL_PRECISION)
            keys = sorted(ends)
            np.savez(out / f"{stem}_bounds.npz", parameter=np.array([k for k, _ in keys]),
                     side=np.array([s for _, s in keys]), point=np.array([ends[key][1] for key in keys]),
                     piece=np.array([ends[key][2] for key in keys]), epsilon=np.array(epsilon))
            print(f"{name}: {len(pieces)} pieces after {growths} growths; {len(failed)} faces fail; "
                  f"{len(not_optimal)} solves not optimal; proven {bool(table.proven.all())}", flush=True)
            held = int((table.proven_low_at_failed_face != "").sum() + (table.proven_high_at_failed_face != "").sum())
            if failed:
                print(f"{name}: {held} of {2 * len(table)} ends lie on a failed face (the region stops them); the "
                      f"region must grow at the {len(failed)} faces in {stem}_failed_faces.csv", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("mechanisms", nargs="*", default=list(core.MECHANISMS))
    parser.add_argument("--region", type=lambda path: core.HERE / path, default=start_point.OUT)
    parser.add_argument("--verified", type=lambda path: core.HERE / path, default=vr.OUT)
    parser.add_argument("--out", type=lambda path: core.HERE / path, default=OUT)
    parser.add_argument("--most-growths", type=int, default=MOST_GROWTHS)
    arguments = parser.parse_args()
    main(arguments.mechanisms, arguments.region, arguments.verified, arguments.out, arguments.most_growths)
