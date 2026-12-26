"""The base point of a mechanism: the point of the allowed box nearest to the published point at which every law of
the priors holds.

The published point of a mechanism can break a law. For example, k of OH + H2O2 <=> H2O + HO2 in GRI-Mech 3.0 is above
the collision limit above 1670 K. The base point p_b is the solution of one linear program over all N parameters of the
mechanism:

    p_b = argmin sum_j |p_j - p0_j| / w_j    subject to    low <= p <= high,    G p <= h,

with p0 the published point, w_j the allowed width of parameter j and G p <= h the rows of the priors with every
parameter as a column (priors.rows_of). The absolute values become linear with one more variable t_j for each
parameter: t_j >= p_j - p0_j and t_j >= p0_j - p_j, and the objective is sum_j t_j / w_j. When the published point is in
the box and obeys every law, p_b = p0. When the program has no solution, no point of the box obeys the laws.

The rows hold at the temperatures of the grid of the laws. The solution can be on a law at two grid temperatures and
break it between them. Thus base_table searches the solution for a break between the grid temperatures, adds the
temperature of each break to the laws and solves again, until the search finds no break (law_cuts.py).

Step 4 writes results/parameters/base_points.csv (parameters.base_point: true): one row per parameter and mechanism,
with the published value and the base value. The later steps take the base point in place of the published point:
step 6 simulates there, step 7 takes the sensitivities there, the parameters that are not active stay at their base
values (parameter_space.base_values), and the search for the largest group starts there.
"""
import numpy as np
import pandas as pd
from scipy.optimize import linprog

from minimal import law_cuts
from minimal import priors as prior_laws

# A change smaller than this fraction of the allowed width is a rounding error of the linear program, not a move.
SAME = 1e-9
# The largest excess G p - h of a row that counts as holding.
HOLDS = 1e-9


def nearest_point(published, low, high, width, G, h):
    """Return the base point of the module docstring, or None when the linear program has no solution. A change smaller
    than SAME times the allowed width is set to zero."""
    n = len(published)
    identity = np.eye(n)
    # the variables are [p, t]
    A_ub = np.vstack([np.hstack([identity, -identity]),                 # p - t <= p0
                      np.hstack([-identity, -identity]),                # -p - t <= -p0
                      np.hstack([G, np.zeros((len(h), n))])])           # G p <= h
    b_ub = np.concatenate([published, -published, h])
    bounds = [(lo, hi) for lo, hi in zip(low, high)] + [(0, None)] * n
    result = linprog(np.r_[np.zeros(n), 1 / width], A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
    if result.status != 0:
        return None
    point = result.x[:n]
    point = np.where(np.abs(point - published) <= SAME * width, published, point)
    return np.clip(point, low, high)


def base_table(name, parameters):
    """Return the base point of mechanism name as a table (one row per parameter of the mechanism), with the number of
    rows of the priors, the rows that fail at the published point and the temperatures that the loop added (law_cuts).
    Stop the run when no point of the box obeys the laws, when the rounded base point breaks a row, or when the loop
    still finds a break after law_cuts.MOST_ROUNDS rounds."""
    own = parameters[parameters[name].notna()]
    rows = own.index.to_numpy()
    published = own[name].to_numpy(dtype=float)
    low, high = own.allowed_low.to_numpy(dtype=float), own.allowed_high.to_numpy(dtype=float)
    added = []
    for _ in range(law_cuts.MOST_ROUNDS + 1):
        priors = prior_laws.rows_of(name, parameters, rows, own[name])
        point = nearest_point(published, low, high, high - low, priors.G, priors.h)
        if point is None:
            raise SystemExit(f"{name}: no point of the allowed box obeys the laws of the priors; the base point does "
                             "not exist")
        found = law_cuts.failures(name, parameters, own[name], point[None, :])
        if found.empty:
            break
        new = law_cuts.add(name, found, "base point")
        print(law_cuts.described(name, found, new), flush=True)
        added.extend(new)
    else:
        raise SystemExit(f"{name}: the base point still breaks a law between the grid temperatures after "
                         f"{law_cuts.MOST_ROUNDS} rounds")
    excess = priors.excess(point)[0]
    if excess.max(initial=0.0) > HOLDS:
        worst = int(np.argmax(excess))
        raise SystemExit(f"{name}: the base point breaks {priors.names[worst]} by {excess[worst]:.3g}")
    failing = priors.excess(published)[0] > HOLDS
    table = pd.DataFrame({"mechanism": name, "parameter_row": rows, "key": own.key.to_numpy(),
                          "kind": own.kind.to_numpy(), "anchor_K": own.anchor_K.to_numpy(), "published": published,
                          "base": point, "change": point - published,
                          "change_in_widths": (point - published) / (high - low),
                          "outside_box": (published < low) | (published > high)})
    summary = {"rows": len(priors.h), "failing_at_published": [priors.names[r] for r in np.flatnonzero(failing)],
               "fixed_rows": priors.fixed_rows, "added_temperatures": added}
    return table, summary
