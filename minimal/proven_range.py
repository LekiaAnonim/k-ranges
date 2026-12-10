"""Step 10: the proven range of each active parameter, an outer bound of its range in a region.

  1. The region is a box. Along each parameter, it is the verified range of step 9 made REGION_FACTOR times wider
     about its middle, and cut to the allowed box. A point of the region has the coordinates w in [-1, 1]^n, with
     p = middle + half_width w.
  2. Direct simulation gives the misses of the group at SAMPLES_PER_TERM x T(n) random points of the region, with
     T(n) = (n + 1)(n + 2) / 2 the number of terms of a full quadratic in n variables. One point in HELD_BACK_EVERY is
     held back: the fit does not use it.
  3. For each measurement of the group, a least-squares fit gives one quadratic of the miss,
     q_i(w) = c_i + b_i w + w^T A_i w. epsilon_i is the largest error of q_i at the held-back points.
  4. A point fits with the wider uncertainties when |q_i(w)| <= u_i + epsilon_i for each measurement of the group.
     If the error of each q_i is at most epsilon_i everywhere in the region, each point of the feasible set F in the
     region fits with the wider uncertainties. The Shor relaxation puts a matrix W in place of w w^T, with
     [[1, w^T], [w, W]] positive semidefinite and W_jj <= 1 (because w_j^2 <= 1). Each condition on q_i is then
     linear in w and W, and the problem is convex. Its lowest and its highest w_k are bounds on p_k over the points
     of F in the region.
  5. The bounds hold only inside the region. A face of the region that is inside the allowed box passes when the
     relaxation with w_k = 1 (or w_k = -1) has no solution: then no point of F lies on that face. When every such face
     passes, the part of F that is connected to the start point cannot leave the region, and the bounds are the proven
     range. When one face fails, F can leave the region there, thus no bound of any parameter is proven. A face that
     is on the allowed limit needs no test, because F cannot leave the allowed box (region_of).
  6. Each verified end of step 9 fits in direct simulation, thus it is a point of F, and a correct proven range
     contains it. When a bound excludes a verified end by more than BOUND_TOLERANCE of the half-width, epsilon is not
     a bound on the error of the quadratics, and no bound of any parameter is proven. This test needs no simulation.
The proof has two conditions. First, epsilon is the largest error at the held-back points, not a sure bound on the
error at every point. Second, the proof does not exclude a separate part of F at a different place in the allowed
box.

Run verified_range.py first. This step writes <out>/<mechanism>_proven.csv (one row per active parameter) and
<out>/<mechanism>_region.npz (the region, the samples, the misses, the quadratics and epsilon).
run (from k_ranges): python -m minimal.run JOB_FILE, with from_step: 10 and to_step: 10 in the job file
"""

import cvxpy as cp
import numpy as np
from minimal import job


REGION_FACTOR = float(job.setting("proven_range", "region_factor"))
SAMPLES_PER_TERM = int(job.setting("proven_range", "samples_per_term"))
# one point in HELD_BACK_EVERY is held back
HELD_BACK_EVERY = int(job.setting("proven_range", "held_back_every"))
SEED = int(job.setting("proven_range", "seed"))
FEASIBLE = ("optimal", "optimal_inaccurate")
# item 6, as a fraction of the half-width of the region: 100 times the tolerance of the solver (1e-8 in w). A verified
# end on the allowed limit and a bound on the same limit differ by a rounding error (3e-12 in the hand-worked example)
BOUND_TOLERANCE = 1e-6


def region_of(problem, verified):
    """Return the middle and the half-width of the region along each parameter (item 1 of the module docstring).
    Also return, for each parameter, if the low face and the high face of the region are inside the allowed box.
    Only these faces need the test of item 5. The comparison uses the faces before the cut to the allowed box. After
    the cut, middle - half and middle + half can differ from the allowed limit by a rounding error, and a face on the
    allowed limit then seems to be inside the box."""
    middle = (verified.verified_low.to_numpy() + verified.verified_high.to_numpy()) / 2
    half = REGION_FACTOR * (verified.verified_high.to_numpy() - verified.verified_low.to_numpy()) / 2
    low_face_inside, high_face_inside = middle - half > problem.low, middle + half < problem.high
    low = np.where(low_face_inside, middle - half, problem.low)
    high = np.where(high_face_inside, middle + half, problem.high)
    return (low + high) / 2, (high - low) / 2, low_face_inside, high_face_inside


def features(w):
    """Return the columns of a full quadratic in the columns of w: 1, w_j, and w_j w_k for j <= k."""
    j, k = np.triu_indices(w.shape[1])
    return np.hstack([np.ones((len(w), 1)), w, w[:, j] * w[:, k]])


def fitted_quadratics(w, miss, held_back):
    """Return c, b, A of the quadratic of each measurement (item 3) and epsilon, its largest held-back error. A
    point where the simulation of a measurement failed is not used for that measurement."""
    count, n = miss.shape[1], w.shape[1]
    design = features(w)
    j, k = np.triu_indices(n)
    c, b, A, epsilon = np.zeros(count), np.zeros((count, n)), np.zeros((count, n, n)), np.zeros(count)
    for i in range(count):
        usable = np.isfinite(miss[:, i])
        train, test = usable & ~held_back, usable & held_back
        coefficients = np.linalg.lstsq(design[train], miss[train, i], rcond=None)[0]
        c[i], b[i] = coefficients[0], coefficients[1:1 + n]
        quadratic = coefficients[1 + n:]
        A[i, j, k] += np.where(j == k, quadratic, quadratic / 2)
        A[i, k, j] += np.where(j == k, 0.0, quadratic / 2)
        epsilon[i] = np.max(np.abs(design[test] @ coefficients - miss[test, i]))
    return c, b, A, epsilon


def relaxation(c, b, A, wider, objective, extra=()):
    """Return the cvxpy problem of the Shor relaxation (item 4) that minimises objective @ w, and its variable w."""
    count, n = b.shape
    w = cp.Variable(n)
    W = cp.Variable((n, n), symmetric=True)
    moment = cp.bmat([[np.ones((1, 1)), cp.reshape(w, (1, n), order="F")], [cp.reshape(w, (n, 1), order="F"), W]])
    q = c + b @ w + A.reshape(count, n * n, order="F") @ cp.vec(W, order="F")
    constraints = [moment >> 0, q <= wider, q >= -wider, w <= 1, w >= -1, cp.diag(W) <= 1]
    return cp.Problem(cp.Minimize(objective @ w), constraints + [e(w) for e in extra]), w
