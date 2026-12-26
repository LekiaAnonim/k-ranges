"""Step 9: the verified range of each active parameter.

The verified points are the start point and the corners of the walk (walk_to_corners.py). This step simulates the
group again at each of these points. A point counts only when every measurement of the group fits there. The
verified range of parameter k goes from the lowest to the highest value of p_k over the points that count. Each end of
the range is thus a value of p_k at a point of the feasible set F. The true range of p_k over F contains the verified
range: the verified range is an inner bound.

An end of a verified range can stop at the allowed range instead of at the data. The table marks two cases:
  - at_allowed_limit: the end is at the allowed limit of the parameter itself (low, high, both or none). The allowed
    range stops this end; a wider allowed range can give a wider verified range.
  - others_at_limit_low_end, others_at_limit_high_end: the other parameters that are at their allowed limit at the
    point of that end ("12 high; 35 low"). The allowed range of these parameters can also stop the end: the walk could
    not move them further, thus a wider allowed range for them can let the end move.
"At the limit" means within END_TOLERANCE of the allowed width (the walk stops a step at this distance).
With priors (priors.use_priors), a point counts only when every row of the priors also holds there, and the columns
priors_at_low_end and priors_at_high_end give the rows of the priors that hold each end.

Run walk_to_corners.py first. This step writes <out>/<mechanism>_verified.csv (one row per active parameter) and
<out>/<mechanism>_verified_points.npz (the points, their misses and whether each point counts).
run (from k_ranges): python -m minimal.run JOB_FILE, with from_step: 9 and to_step: 9 in the job file
"""

import numpy as np
import pandas as pd

from minimal import priors as prior_laws


def verified_table(problem, points, counts):
    """Return one row per active parameter: the verified range and the point that gives each end."""
    rows = []
    for k, row in enumerate(problem.rows):
        values = np.where(counts, points[:, k], np.nan)
        low, high = int(np.nanargmin(values)), int(np.nanargmax(values))
        rows.append({"parameter_row": row, "key": problem.parameters.key[row], "kind": problem.kinds[k],
                     "published": problem.published[k], "base": problem.base[k], "allowed_low": problem.low[k],
                     "allowed_high": problem.high[k], "verified_low": values[low], "verified_high": values[high],
                     "low_point": low, "high_point": high})
    return pd.DataFrame(rows)


def limits_at_point(problem, point, tolerance):
    """Return 'low', 'high' or '' for each active parameter: the allowed limit that the parameter is at in this point,
    within tolerance of the allowed width."""
    at_low = np.abs(point - problem.low) <= tolerance * problem.width
    at_high = np.abs(problem.high - point) <= tolerance * problem.width
    return np.where(at_low, "low", np.where(at_high, "high", ""))


def mark_allowed_limits(problem, points, table, tolerance):
    """Return the table with the columns at_allowed_limit, others_at_limit_low_end and others_at_limit_high_end (module
    docstring)."""
    table = table.copy()
    own, others = [], {"low": [], "high": []}
    for k, row in enumerate(problem.rows):
        sides = []
        for side in ("low", "high"):
            limits = limits_at_point(problem, points[int(table[f"{side}_point"][k])], tolerance)
            if limits[k] == side:
                sides.append(side)
            others[side].append("; ".join(f"{problem.rows[j]} {limits[j]}" for j in range(len(problem.rows))
                                          if j != k and limits[j]))
        own.append("both" if len(sides) == 2 else sides[0] if sides else "none")
    table["at_allowed_limit"] = own
    table["others_at_limit_low_end"] = others["low"]
    table["others_at_limit_high_end"] = others["high"]
    return table


def mark_priors(problem, points, table, tolerance):
    """Return the table with the columns priors_at_low_end and priors_at_high_end: the rows of the priors that hold
    the point of each end (priors.rows_on_edge), or '' without priors. A prior that holds an end can stop it, as an
    allowed limit can."""
    table = table.copy()
    for side in ("low", "high"):
        table[f"priors_at_{side}_end"] = ["; ".join(prior_laws.rows_on_edge(problem, points[int(i)], tolerance))
                                          for i in table[f"{side}_point"]]
    return table


def limit_summary(table):
    """Return one line: how many ends are at their own allowed limit, and how many other ends are at a point where
    another parameter is at its allowed limit."""
    own = sum(int(a in (side, "both")) for a in table.at_allowed_limit for side in ("low", "high"))
    others = sum(int(a not in (side, "both") and bool(o)) for side in ("low", "high")
                 for a, o in zip(table.at_allowed_limit, table[f"others_at_limit_{side}_end"]))
    return (f"{own} of {2 * len(table)} ends are at the allowed limit of their parameter; {others} other ends are at a "
            f"point where another parameter is at its allowed limit")
