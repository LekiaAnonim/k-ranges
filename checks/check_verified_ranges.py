"""This is the check of step 9 on the hand-worked example, where the true answer is known from direct simulation.

The example has two parameters (ln k0(Ar) of H + O2 + M and ln k of H + O2 <=> O + OH, both at 1000 K) and three
measurements (A, B, C); the other parameters stay at their published values. A grid of GRID_POINTS x GRID_POINTS
points over the allowed box is simulated directly. At each grid point we know which measurements fit.

For each mechanism, the check takes as the group the largest set of A, B and C that fits at a grid point, and as the
start point the grid point where this set fits with the smallest largest |miss| / u. It finds the sensitivities at
the start point by forward differences and the region of step 8a with region.ridge_region. Then it runs the
region loop and the direct checks of verified_ranges.py from this one region.

1. Each verified range contains the value of every grid point where the whole group fits (the shortfall is 0). An
   end that stops short of such a grid point is not the end of the range.
2. Each end fits every measurement of the group in direct simulation.
3. The region loop finishes: no end lies on an edge of the region inside the allowed box.
4. Each end is tight: on the line one step BEYOND past the end (the other parameter at SCAN_POINTS values over its
   allowed range, each simulated directly), no point fits the whole group. An end at an allowed limit has no
   such line. Check 1 alone is weak when few grid points fit the group (Burke and Glarborg: 2 or 3).
5. A piece that takes the samples of an earlier piece stays uniformly sampled (verified_ranges.reused_samples). This
   check needs no simulation. It uses the frame (start point, directions) of REUSE_MECHANISM in the laptop test. The
   test needs independent uniform points, which hit-and-run does not give: two hit-and-run chains of one piece differ
   by the Kolmogorov-Smirnov test (p down to 1e-11), because the points of a chain are correlated. Thus the check uses
   a source piece about the centre of the allowed box whose z box lies inside the allowed box (half-width
   SOURCE_HALF_WIDTH in z). Such a piece is a
   parallelepiped, and z drawn uniformly in its box gives exactly uniform, independent points. From the source it
   makes a larger piece (ENLARGE_DIRECTIONS directions 1.5 times wider) and a half. For each, it draws REUSE_COUNT
   points, replaces them by source samples with reused_samples, and compares each coordinate z with a new
   independent sample of the piece (two-sample Kolmogorov-Smirnov test). The check passes when the smallest p-value
   over the coordinates is at least SMALLEST_P. The control: the simple rule (all source samples in the piece, then
   new points up to the count) must fail the same test for the larger piece; thus the test can see a biased sample.
   Reported: the part of the samples that a saved piece of the laptop test takes from itself when it becomes 1.5
   times wider in 2 and in 9 directions (piece 4 of growth 1 of Glarborg had 9 failed faces), and the simulations of
   each saved piece before and after changes 1 and 2 of the "Scale" section of PLAN.md.
The check writes results/verified_ranges_check/check.csv and the grid of each mechanism (grid_<mechanism>.npz).
usage (from k_ranges): python -m checks.check_verified_ranges [MECHANISM ...] [--reuse-only]
"""
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
from scipy.stats import ks_2samp

from minimal import core
from minimal import fit_test
from minimal import parameter_space as space
from standard import region
from minimal import sensitivities as sens
from standard import surrogate
from standard import verified_ranges as vr

OUT = core.RESULTS / "verified_ranges_check"
PARAMETER_ROWS = np.array([25, 35])
MEASUREMENT_ROWS = [262, 542, 214]
LABELS = "ABC"
GRID_POINTS = 21
BEYOND = 0.01
SCAN_POINTS = 401
REUSE_MECHANISM = "Glarborg 2018"
REUSE_REGION = core.RESULTS / "start_point_test"
REUSE_PIECES = core.RESULTS / "proven_ranges_test"
ENLARGE_DIRECTIONS = 2                  # the larger piece of check 5 is wider in this many directions
SOURCE_HALF_WIDTH = 0.02                # the half-width in z of the source piece of check 5
REUSE_COUNT = 2000
REUSE_SEED = 5
SMALLEST_P = 1e-3


def example_problem(name, parameters, measurements):
    """Return the parts of the example that do not depend on the group: the published point, the allowed box and
    the three measurements."""
    published = parameters.loc[parameters[name].notna(), name].copy()
    low = parameters.allowed_low[PARAMETER_ROWS].to_numpy()
    high = parameters.allowed_high[PARAMETER_ROWS].to_numpy()
    return published, low, high, measurements.loc[MEASUREMENT_ROWS]


def direct_grid(pool, name, published, low, high, rows):
    """Return the grid axes and the direct misses in uncertainties (a, b, measurement); kept in grid_<stem>.npz."""
    path = OUT / f"grid_{core.core_file(name).stem}.npz"
    a, b = np.linspace(low[0], high[0], GRID_POINTS), np.linspace(low[1], high[1], GRID_POINTS)
    if path.exists():
        saved = np.load(path)
        if np.array_equal(saved["a"], a) and np.array_equal(saved["b"], b):
            return a, b, saved["miss"]
    points = np.array([(x, y) for x in a for y in b])
    holder = vr.Problem(name, PARAMETER_ROWS, published, low, high, rows, np.ones(len(rows), bool), points[0],
                        np.ones((len(rows), 2)), np.eye(2), -np.ones(2), np.ones(2))
    ln_tau, _ = vr.simulate_points(pool, holder, points)
    miss = ((ln_tau - holder.ln_measured[None, :]) / holder.u[None, :]).reshape(GRID_POINTS, GRID_POINTS, -1)
    np.savez(path, a=a, b=b, miss=miss)
    return a, b, miss


def example(pool, name, parameters, measurements):
    """Return the example of one mechanism after step 9: the problem, the pieces, the verified ends, the number of
    growths, whether the loop finished, the grid axes and the mask of the grid points where the group fits. Step 10
    (check_proven_ranges.py) uses it too."""
    published, low, high, rows = example_problem(name, parameters, measurements)
    a, b, miss = direct_grid(pool, name, published, low, high, rows)
    fits = np.abs(miss) <= 1
    count = fits.sum(axis=2)
    best = count.max()
    sets = {tuple(fits[i, j]) for i, j in zip(*np.nonzero(count == best))}
    group = np.array(max(sets, key=lambda s: int((np.all(fits == np.array(s), axis=2)).sum())))
    members = np.all(fits[:, :, group], axis=2)
    margin = np.where(members, np.max(np.abs(miss[:, :, group]), axis=2), np.inf)
    i, j = np.unravel_index(np.argmin(margin), margin.shape)
    start = np.array([a[i], b[j]])
    # the sensitivities at the start point (forward differences, as sens.forward_sensitivities)
    holder = vr.Problem(name, PARAMETER_ROWS, published, low, high, rows, group, start,
                        np.ones((3, 2)), np.eye(2), -np.ones(2), np.ones(2))
    steps = np.array([sens.STEP_LN, sens.STEP_LN])
    moved = np.array([start + np.eye(2)[k] * steps[k] for k in range(2)])
    ln_tau, _ = vr.simulate_points(pool, holder, np.vstack([start[None, :], moved]))
    S = ((ln_tau[1:] - ln_tau[0][None, :]) / steps[:, None]).T
    start_miss = ln_tau[0] - holder.ln_measured
    Vt, _, z_low, z_high = region.ridge_region(start_miss[group], S[group], holder.u[group],
                                                    low - start, high - start)
    problem = vr.Problem(name, PARAMETER_ROWS, published, low, high, rows, group, start, S, Vt, z_low, z_high)
    print(f"{name}: group {''.join(l for l, g in zip(LABELS, group) if g)} "
          f"({int(members.sum())} of {members.size} grid points); start ({start[0]:.4f}, {start[1]:.4f})",
          flush=True)
    pieces = [vr.Piece(problem.z_low, problem.z_high, surrogate.SEED)]
    pieces, verified, growths, finished = vr.ranges(pool, problem, pieces,
                                                   log=lambda text: print(f"{name}:{text}", flush=True))
    return problem, pieces, verified, growths, finished, a, b, members


def saved_pieces(path):
    """Return the pieces of a pieces file with their samples, not fitted."""
    data = np.load(path)
    return [vr.Piece(data[f"{j}_z_low"], data[f"{j}_z_high"], int(data[f"{j}_seed"]), x=data[f"{j}_x"],
                     held_back=data[f"{j}_held_back"], ln_tau=data[f"{j}_ln_tau"], status=data[f"{j}_status"])
            for j in range(int(data["count"]))]


def drawn_points(problem, piece, count, seed):
    """Return count hit-and-run points of a piece (the rules of verified_ranges.build_piece)."""
    widths = vr.widths_along_parameters(problem, piece.z_low, piece.z_high)
    A, b = problem.polytope(piece.z_low, piece.z_high)
    return surrogate.hit_and_run(A, b, count, np.maximum(widths, 1e-12) / len(problem.start), seed)


def smallest_p(problem, first, second):
    """Return the smallest Kolmogorov-Smirnov p-value over the coordinates z of two sets of points."""
    z_first, z_second = (((points - problem.start) / problem.width) @ problem.Vt.T for points in (first, second))
    return min(ks_2samp(z_first[:, k], z_second[:, k]).pvalue for k in range(z_first.shape[1]))


def larger_piece(problem, piece, directions, seed):
    """Return the piece made 1.5 times wider along the first `directions` directions (half to each side), cut to the
    allowed box."""
    z_low, z_high = piece.z_low.copy(), piece.z_high.copy()
    extra = 0.25 * (z_high - z_low)
    z_low[:directions] = np.maximum(z_low[:directions] - extra[:directions], problem.box_z_low[:directions])
    z_high[:directions] = np.minimum(z_high[:directions] + extra[:directions], problem.box_z_high[:directions])
    return vr.Piece(z_low, z_high, seed)


def uniform_points(problem, piece, count, rng):
    """Return count independent uniform points of a piece whose z box lies inside the allowed box."""
    z = rng.uniform(piece.z_low, piece.z_high, size=(count, len(piece.z_low)))
    return problem.start + problem.width * (z @ problem.Vt)


def check_sample_reuse(parameters, measurements):
    """Check 5 (module docstring). Return True when it passes."""
    problem = vr.problem_of(REUSE_MECHANISM, parameters, measurements, REUSE_REGION)
    rng = np.random.default_rng(REUSE_SEED)
    n = len(problem.start)
    middle = problem.z_of(problem.centre)                       # the centre of the allowed box, in z
    source = vr.Piece(middle - SOURCE_HALF_WIDTH, middle + SOURCE_HALF_WIDTH, 0)
    signs = np.array([[(-1) ** (j >> k & 1) for k in range(n)] for j in range(2 ** n)])
    corners = problem.start + problem.width * ((middle + 1.5 * SOURCE_HALF_WIDTH * signs) @ problem.Vt)
    if not all(problem.inside_box(c) for c in corners):
        raise ValueError("the source piece of check 5 and its larger pieces must lie inside the allowed box")
    stored = uniform_points(problem, source, REUSE_COUNT, rng)
    source.x = (stored - problem.centre) / problem.half
    source.ln_tau = np.zeros((REUSE_COUNT, len(problem.u)))
    source.status = np.zeros((REUSE_COUNT, len(problem.u)), dtype=int)
    passed = True
    for label, target, control in ((f"larger piece ({ENLARGE_DIRECTIONS} directions)",
                                    larger_piece(problem, source, ENLARGE_DIRECTIONS, 1), True),
                                   ("half", vr.split(source, 1)[0], False)):
        drawn = uniform_points(problem, target, REUSE_COUNT, rng)
        points, _, status = vr.reused_samples(problem, target, drawn, [source])
        taken = int((status >= 0).any(axis=1).sum())
        fresh = uniform_points(problem, target, REUSE_COUNT, rng)
        p_rule = smallest_p(problem, points, fresh)
        text = f"5. {label}: {taken} of {REUSE_COUNT} points taken from the source; smallest p-value {p_rule:.3g}"
        passed &= p_rule >= SMALLEST_P
        if control:
            old = stored[vr.inside(problem, target, stored)][:REUSE_COUNT]
            p_simple = smallest_p(problem, np.vstack([old, drawn[:REUSE_COUNT - len(old)]]), fresh)
            text += f"; control (simple rule, {len(old)} source points): smallest p-value {p_simple:.3g}"
            passed &= p_simple < SMALLEST_P
        print(text, flush=True)
    pieces = saved_pieces(REUSE_PIECES / f"{core.core_file(REUSE_MECHANISM).stem}_pieces.npz")
    for directions in (2, 9):
        target = larger_piece(problem, pieces[4], directions, 1)
        drawn = drawn_points(problem, target, len(pieces[4].x), 1)
        _, _, status = vr.reused_samples(problem, target, drawn, [pieces[4]])
        print(f"   saved piece 4, 1.5 times wider in {directions} directions: {int((status >= 0).any(axis=1).sum())} "
              f"of {len(pieces[4].x)} samples taken from it", flush=True)
    for j, piece in enumerate(pieces):
        widths = vr.widths_along_parameters(problem, piece.z_low, piece.z_high)
        at_point = np.abs(problem.slopes) * widths[None, :] / problem.u[:, None] > sens.ACTIVE_LIMIT
        fitted, held = vr.sample_counts(problem, at_point)
        largest = int(at_point.sum(axis=1).max())
        before = surrogate.SAMPLES_PER_TERM * surrogate.quadratic_terms(largest) * len(problem.u)
        after = int(fitted.sum() + held * problem.group.sum())
        print(f"   saved piece {j}: simulations before {before}, after {after} (changes 1 and 2, without the samples "
              f"taken from earlier pieces)", flush=True)
    print(f"5. sample reuse {'PASS' if passed else 'FAIL'}", flush=True)
    return passed


def main(names, reuse_only=False):
    OUT.mkdir(parents=True, exist_ok=True)
    parameters = pd.read_csv(space.OUT / "parameters.csv")
    measurements = pd.read_csv(core.MEASUREMENTS)
    table, all_pass = [], check_sample_reuse(parameters, measurements)
    if reuse_only:
        return
    with ProcessPoolExecutor(max_workers=fit_test.WORKERS) as pool:
        for name in names:
            started = time.perf_counter()
            problem, pieces, verified, growths, finished, a, b, members = example(pool, name, parameters, measurements)
            low, high, group = problem.low, problem.high, problem.group
            grid_values = [a[np.nonzero(members)[0]], b[np.nonzero(members)[1]]]
            for k in range(2):
                low_end, high_end = verified[(k, 1)][0][k], verified[(k, -1)][0][k]
                shortfall = max(0.0, low_end - grid_values[k].min(), grid_values[k].max() - high_end)
                ends_fit = verified[(k, 1)][3] and verified[(k, -1)][3]
                beyond_fits = {}
                for side, end in (("low", low_end - BEYOND), ("high", high_end + BEYOND)):
                    if end < low[k] or end > high[k]:
                        beyond_fits[side] = 0                     # the end is at an allowed limit
                        continue
                    line = np.empty((SCAN_POINTS, 2))
                    line[:, k] = end
                    line[:, 1 - k] = np.linspace(low[1 - k], high[1 - k], SCAN_POINTS)
                    ln_line, _ = vr.simulate_points(pool, problem, line)
                    beyond_fits[side] = int(np.all(np.abs(ln_line - problem.ln_measured)[:, group]
                                                   <= problem.u[group], axis=1).sum())
                passed = shortfall == 0 and ends_fit and finished and not any(beyond_fits.values())
                all_pass &= passed
                table.append({"mechanism": name, "parameter_row": PARAMETER_ROWS[k],
                              "kind": parameters.kind[PARAMETER_ROWS[k]], "key": parameters.key[PARAMETER_ROWS[k]],
                              "group": "".join(l for l, g in zip(LABELS, group) if g),
                              "verified_low": low_end, "verified_high": high_end,
                              "grid_lowest_that_fits": grid_values[k].min(),
                              "grid_highest_that_fits": grid_values[k].max(), "shortfall": shortfall,
                              "grid_step": (a if k == 0 else b)[1] - (a if k == 0 else b)[0],
                              "direct_simulations_low": verified[(k, 1)][2], "direct_simulations_high": verified[(k, -1)][2],
                              "ends_fit": ends_fit, "fits_beyond_low": beyond_fits["low"],
                              "fits_beyond_high": beyond_fits["high"], "pieces": len(pieces), "growths": growths,
                              "loop_finished": finished, "pass": passed})
                print(f"  {parameters.kind[PARAMETER_ROWS[k]]} {parameters.key[PARAMETER_ROWS[k]]}: verified "
                      f"{low_end:.4f} to {high_end:.4f}; grid points that fit {grid_values[k].min():.4f} to "
                      f"{grid_values[k].max():.4f}; shortfall {shortfall:.4f}; ends fit {ends_fit}; points that fit {BEYOND} "
                      f"beyond the ends: {beyond_fits['low']} low, {beyond_fits['high']} high; "
                      f"{'PASS' if passed else 'FAIL'}", flush=True)
            print(f"{name}: {len(pieces)} pieces, {growths} growths, loop finished {finished} "
                  f"({time.perf_counter() - started:.0f} s)", flush=True)
    pd.DataFrame(table).to_csv(OUT / "check.csv", index=False, float_format=core.FULL_PRECISION)
    print("all checks pass" if all_pass else "some checks FAIL", flush=True)


if __name__ == "__main__":
    arguments = [a for a in sys.argv[1:] if a != "--reuse-only"]
    main(arguments or list(core.MECHANISMS), "--reuse-only" in sys.argv[1:])
