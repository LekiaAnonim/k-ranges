"""Step 8, second part: the corners of the feasible set of the group.

The feasible set F is the set of points p in the allowed box where every measurement of the group fits. For each
active parameter k, F has a low corner (a point of F with the lowest p_k) and a high corner (a point of F with the
highest p_k). A walk finds each corner. It starts at the start point of largest_group.py, which is in F. Each round
has three parts:
  1. At the current point p, direct simulation gives the misses of the group, and central differences give the
     slopes S (problem.central_slopes).
  2. A linear program finds the step s that moves p_k as far as possible to its side, with
     |miss_i + S_i s| <= band_i for every measurement of the group, |s_j| <= radius x (allowed width of parameter j)
     and p + s in the allowed box. The band is u_i - margin_i, but never smaller than |miss_i|. Thus the step s = 0
     is a solution. The margin is curvature_i x radius^2 (item 3).
  3. Direct simulation at p + s. The error of the linear model of measurement i is
     |miss_i(p + s) - (miss_i + S_i s)|. The new curvature_i is this error divided by the square of the step size
     (the largest |s_j| / allowed width), or CURVATURE_MEMORY x the earlier curvature_i when this is larger. If every
     measurement of the group fits at p + s, the walk moves to p + s and the radius becomes two times larger. If not,
     bisection on the line from p to p + s finds the last point that fits, to END_TOLERANCE of the allowed width. The
     walk moves to this point, and the radius becomes half as large.
The walk stops in three conditions:
  - the program moves p_k by less than END_TOLERANCE of its allowed width, and the margin is zero;
  - the radius becomes smaller than END_TOLERANCE;
  - the walk did MOST_ROUNDS rounds.
When the program cannot move p_k with a margin, the radius becomes half as large. Thus the margin becomes 4 times
smaller. Each point where the walk moves is in F (direct simulation), thus each corner is in F.

Each of the three additions (margin, bisection, central differences) has a reason:
  - The linear program puts measurements exactly on the edge of their uncertainty. The curvature of ln tau then puts
    some of them just outside, and direct simulation rejects the step. The margin keeps the step inside.
  - The margin cannot move a measurement that is already on the edge, because its band is never smaller than
    |miss_i|. Bisection keeps the part of a rejected step that fits.
  - The error of a forward difference is about the curvature times its step. Central differences make the linear
    model more accurate, thus direct simulation rejects fewer steps.
minimal/README.md (limitation 3) gives the test of each addition.

All walks start at the same point, thus the slopes at the start point are the same for each walk. The step calculates
them one time and gives them to each walk. The corners are the same as when each walk calculates them again.

Run largest_group.py first. This step writes <out>/<mechanism>_corners.npz. For each active parameter and each side,
the file has the corner, the misses of the group there, the rounds, the direct simulations and the reason for the stop.
The direct simulations of each walk do not include the slopes at the start point. The file gives these simulations
one time, as start_simulations.
run (from k_ranges): python -m minimal.run JOB_FILE, with from_step: 8.2 and to_step: 8.2 in the job file
"""

import numpy as np
from scipy.optimize import linprog

from minimal import core
from minimal import problem as pr
from minimal import job

# the half-width of the first trust square, as a fraction of each allowed width
FIRST_RADIUS = float(job.setting("walk", "first_radius"))
END_TOLERANCE = float(job.setting("walk", "end_tolerance"))          # as a fraction of the allowed width
# an earlier curvature counts with this factor in each new round
CURVATURE_MEMORY = float(job.setting("walk", "curvature_memory"))
MOST_ROUNDS = int(job.setting("walk", "most_rounds"))


def group_problem(name, out):
    """Return the problem of a mechanism with only the measurements of its group, and the start point."""
    saved = np.load(out / f"{core.core_file(name).stem}_group.npz")
    problem = pr.problem_of(name, saved["parameter_rows"], saved["measurement_rows"][saved["group"]])
    return problem, saved["start"]


def corner_step(problem, miss, S, p, k, sign, radius, margin):
    """Return the step of the linear program (item 2 of the module docstring). sign 1 gives the low corner (the
    program minimises s_k), and sign -1 gives the high corner."""
    band = np.maximum(problem.u - margin, np.abs(miss))
    half = radius * problem.width
    bounds = list(zip(np.maximum(problem.low - p, -half), np.minimum(problem.high - p, half)))
    result = linprog(sign * np.eye(len(p))[k], A_ub=np.vstack([S, -S]),
                     b_ub=np.concatenate([band - miss, band + miss]), bounds=bounds, method="highs")
    if not result.success:
        raise RuntimeError(result.message)
    return result.x


def last_fitting_point(pool, problem, p, step):
    """Return the last point that fits on the line from p (which fits) to p + step (which does not), by bisection to
    END_TOLERANCE of the allowed width. Also return the misses there (None when no point after p fits) and the
    direct simulations."""
    inside, outside, miss_inside, simulations = 0.0, 1.0, None, 0
    while np.max(np.abs((outside - inside) * step) / problem.width) > END_TOLERANCE:
        middle = (inside + outside) / 2
        miss = pr.misses(pool, problem, p + middle * step)[0]
        simulations += len(miss)
        if pr.fits(miss, problem).all():
            inside, miss_inside = middle, miss
        else:
            outside = middle
    return p + inside * step, miss_inside, simulations


def walk(pool, problem, start, start_miss, start_slopes, k, sign):
    """Walk from the start point to the corner of parameter k on one side. Return the corner, the misses of the group
    there, the rounds, the direct simulations and the reason for the stop. All walks start at the same point, thus the
    caller calculates the slopes there (start_slopes) one time, and the direct simulations of the walk do not
    include them."""
    p, miss, S = start.copy(), start_miss, start_slopes
    radius, simulations = FIRST_RADIUS, 0
    curvature = np.zeros(len(miss))
    for rounds in range(1, MOST_ROUNDS + 1):
        if S is None:
            S = pr.central_slopes(pool, problem, p)
            simulations += 2 * S.size
        margin = curvature * radius ** 2
        step = corner_step(problem, miss, S, p, k, sign, radius, margin)
        if abs(step[k]) < END_TOLERANCE * problem.width[k]:
            if not np.any(margin > 0):
                return p, miss, rounds, simulations, "the linear program cannot move the parameter"
            radius /= 2                                   # a smaller square has a margin 4 times smaller
            if radius < END_TOLERANCE:
                return p, miss, rounds, simulations, "the trust square is smaller than END_TOLERANCE"
            continue
        trial_miss = pr.misses(pool, problem, p + step)[0]
        simulations += len(trial_miss)
        size = np.max(np.abs(step) / problem.width)
        error = np.abs(trial_miss - (miss + S @ step))
        # fmax: a failed simulation (nan) does not change the curvature
        curvature = np.fmax(CURVATURE_MEMORY * curvature, error / size ** 2)
        if pr.fits(trial_miss, problem).all():
            p, miss, S, radius = p + step, trial_miss, None, 2 * radius
        else:
            last_point, last_miss, count = last_fitting_point(pool, problem, p, step)
            simulations += count
            radius /= 2
            if last_miss is not None:
                p, miss, S = last_point, last_miss, None
            if radius < END_TOLERANCE:
                return p, miss, rounds, simulations, "the trust square is smaller than END_TOLERANCE"
    return p, miss, rounds, simulations, f"{MOST_ROUNDS} rounds"
