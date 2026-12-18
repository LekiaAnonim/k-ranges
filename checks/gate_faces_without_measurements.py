"""A test on the result of gate test 3 (checks/gate_cut_boxes.py): do the open faces of the outer box pass when the
relaxation leaves out the measurements with a large epsilon?

Gate test 3 stopped after 30 rounds with open faces. At the face points that do not fit, the largest miss is close to
u (median 1.04 u), and epsilon of the measurement with this miss is large (0.3 to 0.8 u). The relaxation uses the
bands u + epsilon, thus it cannot exclude a face that is this close to F.

An outer bound that a subset of the measurements proves is also an outer bound of F: a point of F fits every
measurement, thus it fits each subset. A smaller subset gives a looser bound, but the bound stays valid (under the
same assumption as before: epsilon is a bound of the error of the quadratics of the measurements that stay).

This test needs no new simulations. It uses the samples of gate test 3:
  1. The pieces are the 8 pieces of the last round (round 29). Each is the union of its two halves in pieces.npz.
     The samples are those of samples.npz without the face points of the last round, which the run added after the
     fit. Thus the quadratics and epsilon are those of the last round. Each piece must have at least the number of
     samples of a full fill.
  2. A face of a piece is open when it is on a face of the outer box inside the allowed box. This test does not know
     which faces the pieces inherited as passed, thus it tests all of these faces.
  3. For each threshold t in THRESHOLDS, the relaxation of the piece leaves out each measurement with
     epsilon / u > t in this piece, and it tests each open face with u + epsilon of the other measurements. The
     threshold infinity keeps all measurements: it must give the result of the last round for the faces that failed
     in that round.

The test writes faces_without_measurements.csv (one row per piece, face and threshold) and
left_out_measurements.csv (the measurements that each threshold leaves out, with their conditions) into
<out>/gate_cut_boxes/<mechanism file stem>/.
run (from k_ranges): python -m checks.gate_faces_without_measurements [MECHANISM]
"""
import sys
import time

import cvxpy as cp
import numpy as np
import pandas as pd

from checks import gate_cut_boxes as third_gate
from checks import gate_growing_box as second_gate
from minimal import core
from minimal import job
from minimal import proven_range
from minimal import walk_to_corners

THRESHOLDS = (np.inf, 0.5, 0.2, 0.1, 0.05)
LAST_ROUND = 29


def last_round_pieces(folder, n, round_number=LAST_ROUND, box=None):
    """Return the pieces of a round as they were when the round fitted them, as (number, low, high). The file
    pieces.npz has the pieces after the last round. A piece that the round cut is the union of its two halves. When
    the round made the outer box grow, box (low, high) is the outer box before the growth, and each piece is cut back
    to it. Thus the round must be the last round of the run."""
    final = np.load(folder / "pieces.npz")
    low, high = final["low"], final["high"]
    if box is not None:
        low, high = np.maximum(low, box[0]), np.minimum(high, box[1])
    table = pd.read_csv(folder / "pieces.csv")
    table = table[table["round"] == round_number].set_index("piece")
    assert set(table.index) == set(final["number"]), "pieces.npz is not from this round"
    owner = np.where(table.loc[final["number"], "made_in_round"] == round_number + 1,
                     table.loc[final["number"], "parent"], final["number"])
    pieces = []
    for number in sorted(set(owner)):
        mask = owner == number
        assert mask.sum() in (1, 2), f"piece {number} has {mask.sum()} parts"
        pieces.append((int(number), low[mask].min(axis=0), high[mask].max(axis=0)))
    assert all(len(piece_low) == n for _, piece_low, _ in pieces)
    return pieces


def face_status(c, b, A, wider, k, sign):
    """Return the status of the relaxation with the RLT conditions on the face w_k = sign."""
    program, _ = second_gate.relaxation_with_products(c, b, A, wider, np.zeros(b.shape[1]),
                                                      [lambda v, k=k, s=sign: v[k] == s])
    try:
        program.solve(solver=cp.CLARABEL)
    except cp.SolverError:
        return "solver error"
    return program.status


def main(name):
    out = job.OUT
    problem, _ = walk_to_corners.group_problem(name, out)
    folder = out / third_gate.FOLDER / problem.stem
    n, m = len(problem.rows), len(problem.u)
    rounds = pd.read_csv(folder / "rounds.csv")
    data = np.load(folder / "samples.npz")
    added_after_fit = int(rounds.loc[rounds["round"] == LAST_ROUND, "face_points_do_not_fit"].iloc[0])
    samples = data["point"][:-added_after_fit]
    misses = data["miss"][:-added_after_fit]
    held_back = data["held_back"].astype(bool)[:-added_after_fit]
    failed_before = pd.read_csv(folder / "faces.csv")
    failed_before = failed_before[failed_before["round"] == LAST_ROUND]
    failed_before = set(zip(failed_before["piece"], failed_before["parameter_row"], failed_before["side"]))
    total = int(np.ceil(third_gate.SAMPLES_PER_TERM * (n + 1) * (n + 2) // 2 * third_gate.HELD_BACK_EVERY
                        / (third_gate.HELD_BACK_EVERY - 1)))

    pieces = last_round_pieces(folder, n)
    outer_low = np.min([low for _, low, _ in pieces], axis=0)
    outer_high = np.max([high for _, _, high in pieces], axis=0)
    low_inside, high_inside = outer_low > problem.low, outer_high < problem.high
    measurements = pd.read_csv(core.MEASUREMENTS)
    rows, left_out_rows = [], []
    for number, low, high in pieces:
        middle, half = (low + high) / 2, (high - low) / 2
        mask = third_gate.inside(samples, low, high)
        assert mask.sum() >= total, f"piece {number} has {mask.sum()} samples, fewer than {total}"
        c, b, A, epsilon = proven_range.fitted_quadratics((samples[mask] - middle) / half, misses[mask],
                                                          held_back[mask])
        ratio = epsilon / problem.u
        faces = [(k, side, sign) for k in range(n) for side, sign in (("low", -1.0), ("high", 1.0))
                 if (low_inside[k] and low[k] == outer_low[k] and side == "low")
                 or (high_inside[k] and high[k] == outer_high[k] and side == "high")]
        for threshold in THRESHOLDS:
            keep = ratio <= threshold
            for i in np.flatnonzero(~keep):
                left_out_rows.append({"piece": number, "threshold": threshold,
                                      "measurement_row": problem.measurements.index[i],
                                      "epsilon_over_u": ratio[i]})
            started = time.perf_counter()
            for k, side, sign in faces:
                status = face_status(c[keep], b[keep], A[keep], (problem.u + epsilon)[keep], k, sign)
                rows.append({"piece": number, "parameter_row": problem.rows[k], "side": side,
                             "threshold": threshold, "measurements_left_out": int((~keep).sum()),
                             "status": status, "passed": status in third_gate.PASSED,
                             "failed_in_last_round": (number, problem.rows[k], side) in failed_before})
            passed = sum(r["passed"] for r in rows[-len(faces):])
            print(f"piece {number} ({mask.sum()} samples), epsilon/u > {threshold}: {int((~keep).sum())} of {m} "
                  f"measurements left out, {passed} of {len(faces)} faces pass "
                  f"({time.perf_counter() - started:.0f} s)", flush=True)

    table = pd.DataFrame(rows)
    table.to_csv(folder / "faces_without_measurements.csv", index=False)
    left_out = pd.DataFrame(left_out_rows)
    if len(left_out):
        left_out = left_out.join(measurements[["source", "temperature_K", "pressure_Pa", "signal_target",
                                               "signal_type"]], on="measurement_row")
    left_out.to_csv(folder / "left_out_measurements.csv", index=False)

    baseline = table[np.isinf(table["threshold"]) & table["failed_in_last_round"]]
    print(f"\nall measurements: {int(baseline['passed'].sum())} of the {len(baseline)} faces that failed in round "
          f"{LAST_ROUND} pass now (expected 0; {len(failed_before)} failed in that round)")
    summary = table.groupby("threshold").agg(faces=("passed", "size"), passed=("passed", "sum"),
                                             left_out_median=("measurements_left_out", "median"),
                                             left_out_largest=("measurements_left_out", "max"))
    print(summary.sort_index(ascending=False).to_string())
    if len(left_out):
        named = left_out.drop_duplicates(["threshold", "measurement_row"])
        print("\nthe measurements that each threshold leaves out in at least one piece:")
        for threshold, group in named.groupby("threshold", sort=False):
            print(f"epsilon/u > {threshold}: {len(group)} measurements")
            print(group.groupby("source").agg(count=("measurement_row", "size"),
                                              T_low=("temperature_K", "min"), T_high=("temperature_K", "max"),
                                              p_bar_low=("pressure_Pa", lambda p: p.min() / 1e5),
                                              p_bar_high=("pressure_Pa", lambda p: p.max() / 1e5)).round(1)
                  .to_string())


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "GRI-Mech 3.0")
