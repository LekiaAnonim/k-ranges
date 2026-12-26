"""Step 8, second part: the corners of the feasible set of the group.

The feasible set F is the set of points p in the allowed box where every measurement of the group fits. For each
active parameter k, F has a low corner (a point of F with the lowest p_k) and a high corner (a point of F with the
highest p_k). A walk finds each corner. It starts at the start point of largest_group.py, which is in F. Each round
has three parts:
  1. At the current point p, direct simulation gives the misses of the group, and central differences give the
     slopes S (problem.central_slopes).
  2. Two linear programs find the step s. The band of measurement i is u_i - margin_i. The margin is
     curvature_i x radius^2 (item 3), but never smaller than the edge margin,
     EDGE_MARGIN x u_i x radius / FIRST_RADIUS. The excess e_i of a measurement is the amount by which its linear
     miss is outside its band: |miss_i + S_i s| <= band_i + e_i, with 0 <= e_i <= the excess at p. Thus the step
     s = 0 is a solution, and no measurement goes further outside its band. In both programs,
     |s_j| <= radius x (allowed width of parameter j), p + s is in the allowed box, and s_k does not move p_k away
     from its corner. With priors (priors.use_priors), the step also satisfies the rows of the priors
     (priors.step_rows); they are exact and need no margin. Without the condition on s_k, a test walk of GRI-Mech
     3.0 moved p_k back by 0.074 of the allowed width in one round: the margins became larger with the radius, and
     the first program moved the measurements inside at the cost of p_k.
       a. When a measurement is outside its band at p, the first program finds the smallest total excess,
          sum of e_i / u_i. This program moves the measurements on the edge back inside their band.
       b. The second program moves p_k as far as possible to its side. Its total excess is not larger than the
          total excess of the first program.
  3. Direct simulation at p + s. The error of the linear model of measurement i is
     |miss_i(p + s) - (miss_i + S_i s)|. The new curvature_i is this error divided by the square of the step size
     (the largest |s_j| / allowed width), or CURVATURE_MEMORY x the earlier curvature_i when this is larger. If every
     measurement of the group fits at p + s, the walk moves to p + s. Then the radius becomes two times larger when
     the step moves p_k by END_TOLERANCE of its allowed width or more, and half as large when it does not. If the
     group does not fit at p + s, bisection on the line from p to p + s finds the last point that fits, to
     END_TOLERANCE of the allowed width. The walk moves to this point, and the radius becomes half as large.
The walk tests a step with direct simulation when the step moves p_k by END_TOLERANCE of its allowed width or more.
It also tests a step that makes the total excess smaller and moves some parameter by END_TOLERANCE of its allowed
width or more. The walk stops in three conditions:
  - the programs give no step to test, and the margin is zero;
  - the radius becomes smaller than END_TOLERANCE;
  - the walk did MOST_ROUNDS rounds.
When the programs give no step to test and the margin is not zero, the radius becomes half as large. Thus the margin
becomes 2 to 4 times smaller. Each point where the walk moves is in F (direct simulation), thus each corner is in F.

Each of the five additions (margin, bisection, central differences, the first program, the edge margin) has a
reason:
  - The linear program puts measurements exactly on the edge of their uncertainty. The curvature of ln tau then puts
    some of them just outside, and direct simulation rejects the step. The margin keeps the step inside.
  - Bisection keeps the part of a rejected step that fits. Thus the walk moves to a point where a measurement is on
    its edge.
  - The error of a forward difference is about the curvature times its step. Central differences make the linear
    model more accurate, thus direct simulation rejects fewer steps.
  - Without the first program and the edge margin, the band of a measurement on the edge was never smaller than
    |miss_i|. Thus the program kept this measurement on the edge, a very small change put it outside, and direct
    simulation rejected the next step again. In the cluster run of 2026-12-10, each of the 34 walks of GRI-Mech 3.0
    had a rejected step in every round. The radius became half as large in every round, thus no walk could go
    further than 2 x FIRST_RADIUS of the allowed width. The 34 walks went 0.023 to 0.074 of the allowed width. Each
    of the 34 corners had 6 to 14 measurements above 0.99 u.
  - The curvature margin alone is too small for a measurement at the edge. At the start point of the cluster run,
    4 measurements were at 0.9995 to 1.0000 u. A step of 0.05 of the allowed width changed them by only 0.0001 to
    0.0017 u in direct simulation, but this put them outside. The curvature margin that such an error gives is
    about 0.0001 u. The edge margin (EDGE_MARGIN = 0.01 at the first radius) is about 6 times the largest of these
    changes. The first program moves the measurements on the edge back inside this margin. The edge margin becomes
    smaller with the radius, thus the walk can come close to the edge at the end.
  - A step that only moves measurements inside does not make the radius larger. In a test walk of GRI-Mech 3.0,
    such steps fitted, and the radius became 0.4. Then the margins took much of each band, and p_k moved by only
    0.014 of the allowed width in 8 rounds. A smaller radius makes the margins smaller, thus the next step can move
    p_k.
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

import pandas as pd

from minimal import core
from minimal import problem as pr
from minimal import priors as prior_laws
from minimal import job
from minimal import widen_allowed

# the half-width of the first trust square, as a fraction of each allowed width
FIRST_RADIUS = float(job.setting("walk", "first_radius"))
END_TOLERANCE = float(job.setting("walk", "end_tolerance"))          # as a fraction of the allowed width
# an earlier curvature counts with this factor in each new round
CURVATURE_MEMORY = float(job.setting("walk", "curvature_memory"))
# the smallest margin at the first radius, as a fraction of u; it becomes smaller in proportion to the radius
EDGE_MARGIN = float(job.setting("walk", "edge_margin"))
MOST_ROUNDS = int(job.setting("walk", "most_rounds"))
# when true, step 8.2 continues the earlier walks that can go further (main.continued_walk)
CONTINUE_WALKS = bool(job.setting("walk", "continue_walks"))
# the out folder of an earlier run (relative to k_ranges, or absolute), or None: its start point and corners can be
# points where the walks begin (seed_points)
SEED_FROM = job.setting("walk", "seed_from")
BOX_ROUNDING = 1e-9            # as a fraction of the allowed width (seed_points)


def group_problem(name, out):
    """Return the problem of a mechanism with only the measurements of its group, and the start point. When step 9.2
    widened the allowed ranges (<out>/<mechanism>_allowed.csv exists), the problem has the widened limits."""
    saved = np.load(out / f"{core.core_file(name).stem}_group.npz")
    problem = pr.problem_of(name, saved["parameter_rows"], saved["measurement_rows"][saved["group"]])
    allowed_file = widen_allowed.allowed_path(out, problem.stem)
    if allowed_file.exists():
        widen_allowed.apply(problem, pd.read_csv(allowed_file))
    return problem, saved["start"]


def solved(objective, A_ub, b_ub, bounds):
    """Return the solution of one linear program, or raise an error when HiGHS does not solve it.

    When HiGHS finds the program infeasible, the program is solved once more with the presolve of HiGHS off. The
    presolve can find a feasible program infeasible: in the walk of GRI-Mech 3.0 with the rows of the priors
    (parameter 1, low corner, round 14), the step s = 0 satisfies every row, but HiGHS with presolve finds the program
    infeasible, and HiGHS without presolve solves it. The error stays when the program is infeasible without presolve
    too. checks/check_presolve_retry.py replays this program."""
    result = linprog(objective, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
    if result.status == 2:      # 2: HiGHS finds the program infeasible
        result = linprog(objective, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs", options={"presolve": False})
    if not result.success:
        raise RuntimeError(result.message)
    return result


def corner_step(problem, miss, S, p, k, sign, radius, margin):
    """Return the step of the two linear programs (item 2 of the module docstring), the total excess at p and the
    total excess of the step in the linear model. A total excess is the sum of e_i / u_i. sign 1 gives the low
    corner (the second program minimises s_k), and sign -1 gives the high corner."""
    n, m = len(p), len(miss)
    band = problem.u - margin
    excess_at_p = np.maximum(np.abs(miss) - band, 0.0)
    half = radius * problem.width
    lowest, highest = np.maximum(problem.low - p, -half), np.minimum(problem.high - p, half)
    # a step never moves p_k back: in the low walk p_k goes down or stays, in the high walk p_k goes up or stays
    if sign == 1:
        highest[k] = 0.0
    else:
        lowest[k] = 0.0
    bounds = list(zip(lowest, highest)) + list(zip(np.zeros(m), excess_at_p))
    # the unknowns are (s, e); |miss + S s| <= band + e is S s - e <= band - miss and -S s - e <= band + miss.
    # The rows of the priors (priors.step_rows) are exact, thus they have no band and no excess.
    G, b = prior_laws.step_rows(problem, p)
    A_ub = np.block([[S, -np.eye(m)], [-S, -np.eye(m)], [G, np.zeros((len(b), m))]])
    b_ub = np.concatenate([band - miss, band + miss, b])
    excess_weights = np.concatenate([np.zeros(n), 1 / problem.u])
    total_at_p = float(excess_weights[n:] @ excess_at_p)
    first = None
    if total_at_p > 0:
        first = solved(excess_weights, A_ub, b_ub, bounds)
        smallest = first.fun
        # the second program keeps the total excess of the first; the small addition is for the tolerance of HiGHS
        A_ub = np.vstack([A_ub, excess_weights])
        b_ub = np.append(b_ub, smallest + 1e-6 * (1 + smallest))
    objective = np.concatenate([sign * np.eye(n)[k], np.zeros(m)])
    try:
        x = solved(objective, A_ub, b_ub, bounds).x
    except RuntimeError:
        if first is None:
            raise
        # HiGHS can find the second program infeasible when the bound on the total excess is nearer to the optimum
        # of the first program than its tolerances (Burke H2, parameter 2 high, round 11). The solution of the first
        # program satisfies every constraint of the second, thus the second program is not empty. A bound 100 times
        # looser is tried first; if HiGHS still fails, the step is the solution of the first program.
        b_ub[-1] = smallest + 1e-4 * (1 + smallest)
        try:
            x = solved(objective, A_ub, b_ub, bounds).x
        except RuntimeError:
            x = first.x
    return x[:n], total_at_p, float(excess_weights @ x)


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


def continuation(problem, k, sign, corner, rounds, reason, known):
    """Return the row of known where an earlier walk of parameter k continues, and the reason, or None and the reason
    when the walk does not continue. known has the points of F from the earlier walks (the start point and the
    corners). The farthest known point on the side of the walk is the verified end of step 9. The walk continues from
    this point in two conditions:
      - the earlier walk stopped at its largest number of rounds, and MOST_ROUNDS is larger;
      - the corner of the earlier walk is short of the farthest known point by more than 2 x END_TOLERANCE of the
        allowed width. Then the earlier walk stopped at a local end, and another walk found a point further on.
    The walk does not continue when the farthest known point is within END_TOLERANCE of the allowed width from the
    allowed limit, because it cannot go further. sign 1 is the low side, and sign -1 is the high side."""
    far = int(np.argmin(sign * known[:, k]))
    limit = problem.low[k] if sign == 1 else problem.high[k]
    to_limit = abs(known[far, k] - limit) / problem.width[k]
    if to_limit <= END_TOLERANCE:
        return None, "the farthest known point is at the allowed limit"
    if reason == f"{rounds} rounds" and rounds < MOST_ROUNDS:
        return far, f"the walk stopped at {rounds} rounds ({to_limit:.4f} of the allowed width to the limit)"
    short = sign * (corner[k] - known[far, k]) / problem.width[k]
    if short > 2 * END_TOLERANCE:
        return far, f"its corner is {short:.4f} of the allowed width short of known point {far}"
    return None, "no known point is further"


def earlier_points(folder, problem):
    """Return the start point and the corners of an earlier run in the out folder folder, and a label for each point.
    The earlier run must have the same active parameters as problem, because a point has one value for each active
    parameter."""
    group = np.load(folder / f"{problem.stem}_group.npz")
    if not np.array_equal(group["parameter_rows"], problem.rows):
        raise RuntimeError(f"{folder}: the earlier run of {problem.name} has the active parameters "
                           f"{group['parameter_rows'].tolist()}, but this run has {problem.rows.tolist()}")
    corners = np.load(folder / f"{problem.stem}_corners.npz")
    sides = np.where(corners["side"] == 1, "low", "high")
    labels = ["start point"] + [f"corner of parameter {k} {side}" for k, side in zip(corners["parameter"], sides)]
    return np.vstack([group["start"][None, :], corners["corner"]]), np.array(labels)


def seed_points(pool, problem, folder):
    """Test the start point and the corners of an earlier run (earlier_points) as points where the walks of this run
    can begin. A point passes when three conditions hold:
      - it is in the allowed box of this run;
      - it satisfies every row of the priors of this run (when the job uses priors);
      - every measurement of the group of this run fits there in direct simulation. The fixed parameters have the
        values of this run (problem.base_values), thus the simulation is new also for a measurement that the
        earlier group had.
    Only the points that pass the first two conditions are simulated. A point counts as in the box when it is outside
    by at most BOX_ROUNDING of the allowed width; such a point is moved onto the limit. The earlier corners on an
    allowed limit are outside by up to 4e-14 of the width, because the limits of the two runs differ by rounding.
    Return a dict of arrays: point, label, in_box, priors_hold, simulated, fit_all, miss (nan where not simulated)
    and the number of direct simulations."""
    points, labels = earlier_points(folder, problem)
    outside = np.maximum(problem.low - points, points - problem.high) / problem.width
    in_box = np.all(outside <= BOX_ROUNDING, axis=1)
    points = np.clip(points, problem.low, problem.high)
    priors_hold = (problem.prior_rows.holds_at(points) if problem.prior_rows is not None
                   else np.ones(len(points), dtype=bool))
    simulated = in_box & priors_hold
    miss = np.full((len(points), len(problem.u)), np.nan)
    if simulated.any():
        miss[simulated] = pr.misses(pool, problem, points[simulated])
    fit_all = simulated & pr.fits(miss, problem).all(axis=1)
    return {"point": points, "label": labels, "in_box": in_box, "priors_hold": priors_hold, "simulated": simulated,
            "fit_all": fit_all, "miss": miss, "simulations": int(simulated.sum()) * len(problem.u)}


def begin_of(problem, known, k, sign):
    """Return the row of known where a new walk of parameter k begins: the known point that is farthest on the side
    of the walk (row 0 is the start point). sign 1 is the low side, and sign -1 is the high side. When no other point
    is further than the start point by END_TOLERANCE of the allowed width, the walk begins at the start point."""
    far = int(np.argmin(sign * known[:, k]))
    ahead = sign * (known[0, k] - known[far, k]) / problem.width[k]
    return far if ahead > END_TOLERANCE else 0


def walk(pool, problem, start, start_miss, start_slopes, k, sign, report=None, done_rounds=0):
    """Walk from the start point to the corner of parameter k on one side. Return the corner, the misses of the group
    there, the rounds, the direct simulations and the reason for the stop. All walks start at the same point, thus the
    caller calculates the slopes there (start_slopes) one time, and the direct simulations of the walk do not
    include them. When start_slopes is None, the walk calculates the slopes in its first round and counts these
    simulations. When report is a function, the walk gives it one line of text for each round.

    A walk can also continue an earlier walk (continued_walk in main.py). Then start is a point of F from the earlier
    walks, done_rounds is the number of rounds of the earlier walk, and the walk does at most MOST_ROUNDS - done_rounds
    rounds. The rounds that the walk returns include done_rounds. The radius starts again at FIRST_RADIUS, and the
    curvature starts again at zero."""
    if done_rounds >= MOST_ROUNDS:
        raise ValueError(f"the earlier walk did {done_rounds} rounds; most_rounds ({MOST_ROUNDS}) gives no more rounds")
    p, miss, S = start.copy(), start_miss, start_slopes
    radius, simulations = FIRST_RADIUS, 0
    curvature = np.zeros(len(miss))
    for rounds in range(done_rounds + 1, MOST_ROUNDS + 1):
        if S is None:
            S = pr.central_slopes(pool, problem, p)
            simulations += 2 * S.size
        margin = np.maximum(curvature * radius ** 2, EDGE_MARGIN * problem.u * radius / FIRST_RADIUS)
        step, excess_at_p, excess_of_step = corner_step(problem, miss, S, p, k, sign, radius, margin)
        size = np.max(np.abs(step) / problem.width)
        moves_parameter = abs(step[k]) >= END_TOLERANCE * problem.width[k]
        moves_inside = excess_of_step < excess_at_p - 1e-6 and size >= END_TOLERANCE
        if not (moves_parameter or moves_inside):
            if report:
                report(f"round {rounds}: no step to test, radius {radius:.5f}")
            if not np.any(margin > 0):
                return p, miss, rounds, simulations, "the linear program cannot move the parameter"
            radius /= 2                                   # a smaller square has a margin 4 times smaller
            if radius < END_TOLERANCE:
                return p, miss, rounds, simulations, "the trust square is smaller than END_TOLERANCE"
            continue
        trial_miss = pr.misses(pool, problem, p + step)[0]
        simulations += len(trial_miss)
        error = np.abs(trial_miss - (miss + S @ step))
        # fmax: a failed simulation (nan) does not change the curvature
        curvature = np.fmax(CURVATURE_MEMORY * curvature, error / size ** 2)
        fits = pr.fits(trial_miss, problem).all()
        kept = 1.0
        if fits:
            p, miss, S = p + step, trial_miss, None
            radius = 2 * radius if moves_parameter else radius / 2
        else:
            last_point, last_miss, count = last_fitting_point(pool, problem, p, step)
            simulations += count
            kept = float(np.max(np.abs(last_point - p) / problem.width) / size)
            radius /= 2
            if last_miss is not None:
                p, miss, S = last_point, last_miss, None
        if report:
            report(f"round {rounds}: step {size:.5f} of the width (p_k {step[k] / problem.width[k]:+.5f}), total "
                   f"excess {excess_at_p:.4f} -> {excess_of_step:.4f} in the linear model, "
                   f"{'fits' if fits else f'rejected, {kept:.2f} of the step kept'}; p_k = {p[k]:.4f}, largest "
                   f"|miss| / u {np.max(np.abs(miss) / problem.u):.4f}, radius {radius:.5f}, {simulations} "
                   f"simulations")
        if radius < END_TOLERANCE:
            return p, miss, rounds, simulations, "the trust square is smaller than END_TOLERANCE"
    return p, miss, rounds, simulations, f"{MOST_ROUNDS} rounds"
