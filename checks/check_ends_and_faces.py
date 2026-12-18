"""Check 5 of step 9 and the face-point test of step 10, on the result files of a job (minimal/README.md,
limitations 5 and 8).

Check 5 asks if each verified end is the end of the range. Each verified end of parameter k is a point of step 9
(verified_points.npz) where the whole group fits in direct simulation. The check simulates the group at points
beyond this end point in two directions:
  - "parameter": along parameter k alone. The other parameters stay at their values at the end point.
  - "walk": along the line from the start point through the end point. The other parameters change as they changed
    between the start point and the end point.
A point is BEYOND[j] x (allowed width of k) past the end on parameter k. BEYOND[0] = 0 gives the end point itself,
a control: its misses must be the misses of step 9. When the whole group fits at a point past the end, the verified
end stops short of the true end. When no point fits, the check proves nothing, because another direction can still
lead past the end. An end on the allowed limit has no point past it. A point outside the allowed box in another
parameter is cut to the box.

The face-point test asks why a face of the region failed in step 10. For each failed face, the relaxation of step 10
with w_k = -1 (low face) or w_k = 1 (high face) gives a point w of the region. The test simulates the group directly
at p = middle + half-width x w, and it also calculates the quadratics of step 10 at w itself (w w^T in place of W):
  - The group fits in direct simulation: F reaches the face. The region is too small (limitation 8), and the walk
    stopped short of the true end (limitation 3).
  - The group does not fit in direct simulation, but the quadratics at w fit with the wider uncertainties u + epsilon:
    the quadratics or epsilon are the cause (limitations 6 and 7).
  - Neither fits: the relaxation is the cause, because its W is not w w^T.
One point on a face shows that F (or the relaxation) reaches the face. It does not show where the rest of F is.

This check writes <out>/ends_check.csv (one row per point of check 5) and <out>/faces_check.csv (one row per failed
face). <out> is the results folder of the job (run.results / run.out).
run (from k_ranges): K_RANGES_JOB=JOB_FILE python -m checks.check_ends_and_faces [MECHANISM ...]
"""
import sys

import cvxpy as cp
import numpy as np
import pandas as pd

from minimal import core
from minimal import fit_test
from minimal import job
from minimal import problem as pr
from minimal import proven_range
from minimal import walk_to_corners

# past the verified end, as fractions of the allowed width of the parameter; 0.001 is walk.end_tolerance
BEYOND = (0.0, 0.001, 0.0025, 0.01)
SIDES = {"low": -1.0, "high": 1.0}


def points_past_ends(problem, start, verified, end_points):
    """Return the points of check 5, and one row of description for each point."""
    points, rows = [], []
    for k in range(len(problem.rows)):
        entry = verified.iloc[k]
        for side, sign in SIDES.items():
            index = int(entry[f"{side}_point"])
            end = end_points[index]
            walk_direction = end - start
            directions = {"parameter": np.eye(len(end))[k]}
            if np.sign(walk_direction[k]) == sign:                # the walk moved toward this side
                directions["walk"] = walk_direction / abs(walk_direction[k])
            for name, direction in directions.items():
                for t in BEYOND:
                    if t == 0 and name == "walk":
                        continue                                  # the control is the same point for both
                    step = t * problem.width[k] * (direction if name == "walk" else sign * direction)
                    point = end + step
                    if t > 0 and not problem.low[k] <= point[k] <= problem.high[k]:
                        continue                                  # past the allowed limit of k
                    cut = np.clip(point, problem.low, problem.high)
                    points.append(cut)
                    rows.append({"parameter_row": entry.parameter_row, "key": entry.key, "kind": entry.kind,
                                 "side": side, "direction": name, "beyond": t, "end": end[k], "value": cut[k],
                                 "cut_to_box": bool(np.any(cut != point)), "end_point": index})
    return np.array(points), rows


def check_ends(pool, name, out):
    """Write check 5 of one mechanism and return its table."""
    problem, start = walk_to_corners.group_problem(name, out)
    verified = pd.read_csv(out / f"{problem.stem}_verified.csv")
    saved = np.load(out / f"{problem.stem}_verified_points.npz")
    points, rows = points_past_ends(problem, start, verified, saved["point"])
    print(f"{name}: check 5 simulates {len(points)} points x {len(problem.u)} measurements", flush=True)
    miss = pr.misses(pool, problem, points)
    ratio = np.abs(miss) / problem.u
    table = pd.DataFrame(rows)
    table["outside"] = np.sum(~pr.fits(miss, problem), axis=1)
    table["largest_miss_in_u"] = np.nanmax(ratio, axis=1)
    table["group_fits"] = table.outside == 0
    # the control: the end point again, against the misses of step 9
    ends = table.beyond.to_numpy() == 0
    index = table.end_point.to_numpy()[ends]
    table.loc[ends, "control_difference_in_u"] = np.nanmax(np.abs(miss[ends] - saved["miss"][index]) / problem.u,
                                                           axis=1)
    table.insert(0, "mechanism", name)
    return table


def check_faces(pool, name, out):
    """Write the face-point test of one mechanism and return its table."""
    problem, _ = walk_to_corners.group_problem(name, out)
    proven = pd.read_csv(out / f"{problem.stem}_proven.csv")
    region = np.load(out / f"{problem.stem}_region.npz")
    c, b, A, epsilon = region["c"], region["b"], region["A"], region["epsilon"]
    wider = problem.u + epsilon
    points, rows = [], []
    for k, entry in proven.iterrows():
        for side, sign in SIDES.items():
            if side not in str(entry.failed_faces):
                continue
            face, w = proven_range.relaxation(c, b, A, wider, np.zeros(len(problem.rows)),
                                              [lambda v, k=k, sign=sign: v[k] == sign])
            face.solve(solver=cp.CLARABEL)
            if w.value is None:
                rows.append({"parameter_row": entry.parameter_row, "key": entry.key, "kind": entry.kind,
                             "side": side, "status": face.status})
                continue
            at_w = np.clip(w.value, -1.0, 1.0)
            quadratic = c + b @ at_w + np.einsum("ijk,j,k->i", A, at_w, at_w)
            points.append(region["middle"] + region["half"] * at_w)
            rows.append({"parameter_row": entry.parameter_row, "key": entry.key, "kind": entry.kind, "side": side,
                         "status": face.status, "quadratic_outside": int(np.sum(np.abs(quadratic) > wider)),
                         "largest_quadratic_in_wider": float(np.max(np.abs(quadratic) / wider))})
    table = pd.DataFrame(rows, columns=["parameter_row", "key", "kind", "side", "status", "quadratic_outside",
                                        "largest_quadratic_in_wider"])
    table["outside"], table["largest_miss_in_u"] = np.nan, np.nan
    if points:
        print(f"{name}: the face-point test simulates {len(points)} points x {len(problem.u)} measurements",
              flush=True)
        miss = pr.misses(pool, problem, np.array(points))
        simulated = table.index[table.status.isin(proven_range.FEASIBLE)]
        table.loc[simulated, "outside"] = np.sum(~pr.fits(miss, problem), axis=1)
        table.loc[simulated, "largest_miss_in_u"] = np.nanmax(np.abs(miss) / problem.u, axis=1)
    table["group_fits"] = table.outside == 0
    table["quadratics_fit"] = table.quadratic_outside == 0
    table.insert(0, "mechanism", name)
    return table


def main(names):
    out = job.OUT
    ends, faces = [], []
    with fit_test.simulation_pool() as pool:
        for name in names:
            ends.append(check_ends(pool, name, out))
            faces.append(check_faces(pool, name, out))
            pd.concat(ends).to_csv(out / "ends_check.csv", index=False, float_format=core.FULL_PRECISION)
            pd.concat(faces).to_csv(out / "faces_check.csv", index=False, float_format=core.FULL_PRECISION)
    ends, faces = pd.concat(ends), pd.concat(faces)
    past = ends[ends.beyond > 0]
    print("\nCheck 5: the control (the end point again) differs from step 9 by at most "
          f"{ends.control_difference_in_u.max():.2e} u")
    print(past.groupby(["mechanism", "direction", "beyond"]).group_fits.agg(["sum", "count"]).to_string())
    print("\nFace-point test:")
    print(faces.groupby("mechanism")[["group_fits", "quadratics_fit"]].agg(["sum", "count"]).to_string())


if __name__ == "__main__":
    main(sys.argv[1:] or [n for n in core.MECHANISMS])
