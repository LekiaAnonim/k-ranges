"""Step 9: the verified range of each active parameter.

The verified points are the start point and the corners of the walk (walk_to_corners.py). This step simulates the
group again at each of these points. A point counts only when every measurement of the group fits there. The
verified range of parameter k goes from the lowest to the highest value of p_k over the points that count. Each end of
the range is thus a value of p_k at a point of the feasible set F. The true range of p_k over F contains the verified
range: the verified range is an inner bound.

Run walk_to_corners.py first. This step writes <out>/<mechanism>_verified.csv (one row per active parameter) and
<out>/<mechanism>_verified_points.npz (the points, their misses and whether each point counts).
run (from k_ranges): python -m minimal.run JOB_FILE, with from_step: 9 and to_step: 9 in the job file
"""

import numpy as np
import pandas as pd


def verified_table(problem, points, counts):
    """Return one row per active parameter: the verified range and the point that gives each end."""
    rows = []
    for k, row in enumerate(problem.rows):
        values = np.where(counts, points[:, k], np.nan)
        low, high = int(np.nanargmin(values)), int(np.nanargmax(values))
        rows.append({"parameter_row": row, "key": problem.parameters.key[row], "kind": problem.kinds[k],
                     "published": problem.published[k], "allowed_low": problem.low[k],
                     "allowed_high": problem.high[k], "verified_low": values[low], "verified_high": values[high],
                     "low_point": low, "high_point": high})
    return pd.DataFrame(rows)
