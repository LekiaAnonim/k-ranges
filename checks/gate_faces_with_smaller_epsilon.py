"""A test on the result of gate test 3 (checks/gate_cut_boxes.py): which faces of the outer box can more samples
close, and the samples of which measurements?

More samples make epsilon of a measurement smaller, but they do not change u and they do not change the relaxation.
Thus this test gives each face that fails one of these answers:
  - The face fails also with epsilon = 0 for all measurements (the bands are u). Then more samples cannot make the
    face pass: the relaxation is loose (a cut can help), or F reaches the face (the box must grow).
  - The face passes when epsilon = 0 for the measurements with epsilon / u above a threshold t. Then the samples of
    these measurements can make the face pass. The largest t that makes the face pass gives the smallest set of
    measurements that needs more samples.
  - The face passes when epsilon = 0 for the measurements that are the largest miss at a face point of the round
    that does not fit. Then the samples of these few measurements can make the face pass.
  - The scale s in SCALES multiplies epsilon of all measurements. The largest s that makes the face pass shows how
    much smaller epsilon must become.

The pieces are those of the last round of a run of gate test 3 (default: round 29 of the cluster run in
gate_cut_boxes), as the round fitted them (checks/gate_faces_without_measurements.py). The samples are those before
the face points of the round. This test uses only the faces that fail with all measurements and the full epsilon. It
must find the same failed faces as the run. It needs no new simulations.

The test writes faces_with_smaller_epsilon.csv (one row per piece, face and variant) and
measurements_to_sample.csv (for each face that passes with epsilon = 0 above a threshold: the measurements of the
largest such threshold, with their conditions) into <out>/gate_cut_boxes/<mechanism file stem>/.
run (from k_ranges): python -m checks.gate_faces_with_smaller_epsilon [MECHANISM [FOLDER ROUND]]
"""
import sys
import time

import numpy as np
import pandas as pd

from checks import gate_cut_boxes as third_gate
from checks import gate_faces_without_measurements as without
from minimal import core
from minimal import job
from minimal import proven_range
from minimal import walk_to_corners

THRESHOLDS = (0.5, 0.2, 0.1, 0.05, 0.0)
SCALES = (0.5, 0.25, 0.1)


def main(name, run_folder=third_gate.FOLDER, round_number=without.LAST_ROUND):
    out = job.OUT
    problem, _ = walk_to_corners.group_problem(name, out)
    folder = out / run_folder / problem.stem
    n = len(problem.rows)
    rounds = pd.read_csv(folder / "rounds.csv").set_index("round")
    assert round_number == rounds.index.max(), "the round must be the last round of the run"
    data = np.load(folder / "samples.npz")
    this_round = rounds.loc[round_number]
    added_after_fit = int(this_round["faces_failed"] - this_round["face_points_fit"])
    samples, misses = data["point"][:-added_after_fit], data["miss"][:-added_after_fit]
    held_back = data["held_back"].astype(bool)[:-added_after_fit]
    box = None
    if this_round["growths"] > 0:
        bounds = pd.read_csv(folder / "bounds.csv", float_precision="round_trip")
        before = bounds[bounds["round"] == round_number - 1].set_index("parameter_row").loc[problem.rows]
        box = (before["low"].to_numpy(), before["high"].to_numpy())
    pieces = without.last_round_pieces(folder, n, round_number, box)
    run_faces = pd.read_csv(folder / "faces.csv")
    run_faces = run_faces[run_faces["round"] == round_number]
    worst_rows = set(run_faces.loc[run_faces["result"] != "fits", "worst_measurement_row"])
    worst = np.isin(problem.measurements.index, list(worst_rows))
    print(f"{len(worst_rows)} measurements are the largest miss at a face point of round {round_number}: "
          f"rows {sorted(worst_rows)}", flush=True)
    outer_low = np.min([low for _, low, _ in pieces], axis=0)
    outer_high = np.max([high for _, _, high in pieces], axis=0)
    low_inside, high_inside = outer_low > problem.low, outer_high < problem.high
    measurements = pd.read_csv(core.MEASUREMENTS)
    rows, to_sample = [], []
    for number, low, high in pieces:
        middle, half = (low + high) / 2, (high - low) / 2
        mask = third_gate.inside(samples, low, high)
        c, b, A, epsilon = proven_range.fitted_quadratics((samples[mask] - middle) / half, misses[mask],
                                                          held_back[mask])
        ratio = epsilon / problem.u
        faces = [(k, side, sign) for k in range(n) for side, sign in (("low", -1.0), ("high", 1.0))
                 if (low_inside[k] and low[k] == outer_low[k] and side == "low")
                 or (high_inside[k] and high[k] == outer_high[k] and side == "high")]
        started, failed = time.perf_counter(), 0
        for k, side, sign in faces:
            if without.face_status(c, b, A, problem.u + epsilon, k, sign) in third_gate.PASSED:
                continue
            failed += 1
            face = {"piece": number, "parameter_row": problem.rows[k], "side": side}
            status = without.face_status(c, b, A, problem.u + np.where(worst, 0.0, epsilon), k, sign)
            rows.append({**face, "variant": "epsilon 0 for the largest misses", "measurements_changed":
                         int(worst.sum()), "status": status, "passed": status in third_gate.PASSED})
            largest_threshold = None
            for threshold in THRESHOLDS:
                exact = ratio > threshold
                status = without.face_status(c, b, A, problem.u + np.where(exact, 0.0, epsilon), k, sign)
                rows.append({**face, "variant": f"epsilon 0 above {threshold}", "measurements_changed": int(exact.sum()),
                             "status": status, "passed": status in third_gate.PASSED})
                if rows[-1]["passed"] and largest_threshold is None:
                    largest_threshold = threshold
                    for i in np.flatnonzero(exact):
                        to_sample.append({**face, "threshold": threshold,
                                          "measurement_row": problem.measurements.index[i],
                                          "epsilon_over_u": ratio[i]})
            for scale in SCALES:
                status = without.face_status(c, b, A, problem.u + scale * epsilon, k, sign)
                rows.append({**face, "variant": f"epsilon x {scale}", "measurements_changed": len(ratio),
                             "status": status, "passed": status in third_gate.PASSED})
        print(f"piece {number}: {failed} of {len(faces)} faces fail ({time.perf_counter() - started:.0f} s)",
              flush=True)

    table = pd.DataFrame(rows)
    table.to_csv(folder / "faces_with_smaller_epsilon.csv", index=False)
    chosen = pd.DataFrame(to_sample)
    if len(chosen):
        chosen = chosen.join(measurements[["source", "temperature_K", "pressure_Pa", "signal_target"]],
                             on="measurement_row")
    chosen.to_csv(folder / "measurements_to_sample.csv", index=False)

    faces = table.groupby(["piece", "parameter_row", "side"])
    failed_in_run = set(zip(run_faces["piece"], run_faces["parameter_row"], run_faces["side"]))
    print(f"\n{faces.ngroups} faces fail with all measurements and the full epsilon; the run has "
          f"{len(failed_in_run)} failed faces in round {round_number}, and {len(set(faces.groups) & failed_in_run)} "
          f"of them are the same")
    print(table.groupby("variant", sort=False).agg(faces=("passed", "size"), passed=("passed", "sum"),
                                                   changed_median=("measurements_changed", "median")).to_string())
    exact_variants = table[table["variant"].str.startswith("epsilon 0 above")]
    never = faces.ngroups - exact_variants[exact_variants["passed"]].groupby(["piece", "parameter_row", "side"]).ngroups
    print(f"faces that fail also with epsilon = 0 for all measurements: {never}")
    if len(chosen):
        per_face = chosen.groupby(["piece", "parameter_row", "side"]).size()
        print(f"measurements to sample for a face that can pass: median {per_face.median():.0f}, "
              f"largest {per_face.max()}; {chosen['measurement_row'].nunique()} different measurements in all")
        print(chosen.drop_duplicates("measurement_row").groupby("source").agg(
            count=("measurement_row", "size"), T_low=("temperature_K", "min"), T_high=("temperature_K", "max"),
            p_bar_low=("pressure_Pa", lambda p: p.min() / 1e5), p_bar_high=("pressure_Pa", lambda p: p.max() / 1e5))
              .round(1).to_string())


if __name__ == "__main__":
    arguments = sys.argv[1:]
    if len(arguments) == 3:
        main(arguments[0], arguments[1], int(arguments[2]))
    else:
        main(arguments[0] if arguments else "GRI-Mech 3.0")
