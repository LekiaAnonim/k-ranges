"""Step 8, first part: the largest group of measurements that fit together, and a point where they all fit.

No point of the allowed box fits every measurement. The group is the largest set of measurements that fit at one
point: a maximum feasible subsystem of the conditions |miss_i(p)| <= u_i. The search does not change a measurement or
an uncertainty. It is a sequential mixed-integer linear program in a trust square. Each round has three parts:
  1. At the current point p, direct simulation gives the miss of each measurement, and forward differences give the
     slopes S = d miss / d p.
  2. A mixed-integer linear program finds the step s that fits the most measurements in the linear model. It
     maximises sum y_i, with y_i = 0 or 1 and |miss_i + S_i s| <= u_i + big_i (1 - y_i). The step stays inside the
     trust square (|s_j| <= radius) and inside the allowed box. big_i is the largest value of |miss_i + S_i s| - u_i
     in the square, thus y_i = 0 removes the condition of measurement i. With priors (priors.use_priors), the rows
     of the priors are hard constraints on the step; they are exact, thus a kept point satisfies them.
  3. Direct simulation at p + s. The search keeps the step when more measurements fit than at p. If not, the radius
     becomes half as large and the program runs again with the same slopes.
The search stops when every measurement fits, or when the radius becomes smaller than SMALLEST_RADIUS. The group is
the set of measurements that fit at the last point. This point is the start point of the walk (walk_to_corners.py).

This step writes <out>/<mechanism>_group.npz: the active parameters, the measurements, the start point, the group
and the misses at the start point.
run (from k_ranges): python -m minimal.run JOB_FILE, with from_step: 8.1 and to_step: 8.1 in the job file
                     (also the section group of the job file)
"""

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

from minimal import problem as pr
from minimal import priors as prior_laws
from minimal import job

# the half-width of the first trust square, in units of the parameters (ln k)
FIRST_RADIUS = float(job.setting("group", "first_radius"))
SMALLEST_RADIUS = float(job.setting("group", "smallest_radius"))
# the time limit of one mixed-integer linear program
MILP_SECONDS = float(job.setting("group", "milp_seconds"))


def largest_group_step(miss, S, u, step_low, step_high, prior_G=None, prior_b=None):
    """Return the step of the mixed-integer linear program (item 2 of the module docstring) and the number of
    measurements that fit in the linear model. A measurement without a simulation (nan) cannot be in the group. The
    rows prior_G s <= prior_b of the priors (priors.step_rows) are hard constraints of the program."""
    count, n = S.shape
    simulated = np.isfinite(miss) & np.all(np.isfinite(S), axis=1)
    miss, S = np.where(simulated, miss, 0.0), np.where(simulated[:, None], S, 0.0)
    reach = np.maximum(np.abs(step_low), np.abs(step_high))
    big = np.maximum(0.0, np.abs(miss) + np.abs(S) @ reach - u)
    # the variables are [s, y]; milp minimises, thus the objective is -sum y
    upper = LinearConstraint(np.hstack([S, np.diag(big)]), -np.inf, u + big - miss)
    lower = LinearConstraint(np.hstack([-S, np.diag(big)]), -np.inf, u + big + miss)
    constraints = [upper, lower]
    if prior_G is not None and len(prior_b):
        constraints.append(LinearConstraint(np.hstack([prior_G, np.zeros((len(prior_b), count))]), -np.inf, prior_b))
    result = milp(np.r_[np.zeros(n), -np.ones(count)], constraints=constraints,
                  integrality=np.r_[np.zeros(n), np.ones(count)],
                  bounds=Bounds(np.r_[step_low, np.zeros(count)], np.r_[step_high, simulated.astype(float)]),
                  options={"time_limit": MILP_SECONDS})
    if result.x is None:
        raise RuntimeError(result.message)
    return result.x[:n], int(round(-result.fun))


def search(pool, problem, log=print):
    """Run the search from the base point (problem.base: the published point, or the base point of step 4). Return
    the last point, the misses there and the number of measurements that fit after each kept round."""
    p = problem.base.copy()
    miss = pr.misses(pool, problem, p)[0]
    count, radius, S = int(pr.fits(miss, problem).sum()), FIRST_RADIUS, None
    history = [count]
    log(f"  base point: {count} of {len(miss)} measurements fit")
    while count < len(miss) and radius >= SMALLEST_RADIUS:
        if S is None:
            S = pr.slopes(pool, problem, p, miss)
        step, predicted = largest_group_step(miss, S, problem.u, np.maximum(problem.low - p, -radius),
                                             np.minimum(problem.high - p, radius), *prior_laws.step_rows(problem, p))
        trial_miss = pr.misses(pool, problem, p + step)[0]
        trial_count = int(pr.fits(trial_miss, problem).sum())
        kept = trial_count > count
        log(f"  radius {radius:.4f}: predicted {predicted}, direct {trial_count} ({'kept' if kept else 'not kept'})")
        if kept:
            p, miss, count, S = p + step, trial_miss, trial_count, None
            history.append(count)
        else:
            radius /= 2
    return p, miss, history
