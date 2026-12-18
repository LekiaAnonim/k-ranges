"""A test with a smaller epsilon on the last round of a run of gate test 3 (checks/gate_cut_boxes.py) with cheap cuts.

In a run with cheap cuts, a half keeps the quadratics of its piece and gets new quadratics only for some measurements.
Thus a new fit of each piece from its samples does not give the quadratics of the run, and the test of
checks/gate_faces_with_smaller_epsilon.py does not apply. This test replays the run instead. The replay runs
gate_cut_boxes.main with the same settings, but it does not simulate: each simulation call gets the next misses from
samples.npz of the run. The replay asserts that each new point is the point of the run. Thus the replay makes the
same pieces with the same quadratics. It must find the same failed faces as the run in each round.

For each face that fails in the last round, the test then solves the relaxation again with these changes of epsilon:
  - epsilon = 0 for the measurements that are most often the worst measurement at a failed face of the last round
    (MOST_OFTEN_WORST measurements);
  - epsilon = 0 for all measurements that are the worst measurement at a failed face of the last round;
  - epsilon = 0 for the measurements with epsilon / u above a threshold in THRESHOLDS (0.0 gives epsilon = 0 for all);
  - epsilon x a scale in SCALES for all measurements.
More samples make epsilon smaller, but they do not change u. Thus a face that fails with epsilon = 0 for all
measurements cannot pass when only epsilon becomes smaller.

The test writes faces_with_smaller_epsilon.csv (one row per piece, face and change) into the folder of the run.
run (from k_ranges): python -m checks.gate_replay_smaller_epsilon
"""
import contextlib
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

from checks import gate_cut_boxes as third_gate
from checks import gate_faces_without_measurements as without
from minimal import core
from minimal import job
from minimal import problem as pr
from minimal import walk_to_corners

MECHANISM = "GRI-Mech 3.0"
RUN_FOLDER = "gate_cut_boxes_new_part"                     # the run to replay, and its settings
START_FROM = "gate_cut_boxes_margin"
EARLIER_FOLDERS = ("gate_cut_boxes_cheap_no_margin", "gate_cut_boxes_cheap", "gate_cut_boxes_margin",
                   "gate_cut_boxes")
MARGIN = 1.1
ROUNDS = 3
STARTING_SAMPLES = 16080                                   # the samples in samples.npz before the first round
REPLAY_FOLDER = "gate_cut_boxes_new_part_replay"           # the tables of the replay, to compare with the run
MOST_OFTEN_WORST = 6
THRESHOLDS = (0.5, 0.2, 0.1, 0.0)
SCALES = (0.5, 0.25, 0.1)
POINT_TOLERANCE = 1e-8
WORKERS = 6


class SavedSimulations:
    """Give the misses of the run in the order of the run, in place of simulations. The first call is for the known
    fitting points, which the run does not keep in samples.npz; it gets misses of 0."""

    def __init__(self, points, misses, start, problem):
        self.points, self.misses, self.next, self.problem = points, misses, start, problem
        self.calls, self.largest_point_change = 0, 0.0

    def __call__(self, pool, problem, points):
        points = np.atleast_2d(points)
        self.calls += 1
        if self.calls == 1:
            return np.zeros((len(points), len(problem.u)))
        rows = slice(self.next, self.next + len(points))
        self.next += len(points)
        change = float(np.max(np.abs(self.points[rows] - points))) if len(points) else 0.0
        self.largest_point_change = max(self.largest_point_change, change)
        assert change <= POINT_TOLERANCE, f"the replay makes a different point (change {change})"
        columns = self.problem.measurements.index.get_indexer(problem.measurements.index)
        return self.misses[rows][:, columns]


def face_statuses(face):
    """Return the status of the relaxation of one face for each change of epsilon."""
    c, b, A, k, sign, u, changes = face
    return [without.face_status(c, b, A, u + epsilon, k, sign) for _, _, epsilon in changes]


def replay_run(on_cut=None, on_half=None):
    """Replay the run with the saved misses, assert that it finds the failed faces of the run, and return the problem,
    the folder of the run and the failed faces (with their round, piece, face and quadratics). on_cut(round, quadratics,
    piece_low, piece_high, part_low, part_high) is called for each half that a cut makes. on_half(round, piece,
    samples, misses, held_back, quadratics) is called when a half of a cheap cut gets its quadratics."""
    out = job.OUT
    stem = walk_to_corners.group_problem(MECHANISM, out)[0].stem
    run = out / RUN_FOLDER / stem
    data = np.load(run / "samples.npz")
    points, misses = data["point"], data["miss"]
    problem_holder, failed_faces = {}, []
    tables_written = [0]

    real_starting_samples = third_gate.starting_samples

    def starting_samples(problem, out_folder, folder):
        problem_holder["problem"] = problem
        saved = real_starting_samples(problem, out_folder, out_folder / EARLIER_FOLDERS[0] / problem.stem)
        assert len(saved[0]) == STARTING_SAMPLES and np.array_equal(saved[0], points[:STARTING_SAMPLES]), \
            "the start of samples.npz of the run is not the samples of the earlier run"
        simulations.problem = problem
        return (points[:STARTING_SAMPLES], misses[:STARTING_SAMPLES], data["held_back"][:STARTING_SAMPLES].astype(bool),
                data["complete"][:STARTING_SAMPLES].astype(bool))

    real_face_test = third_gate.face_test

    def face_test(piece, k, sign, wider):
        status, w = real_face_test(piece, k, sign, wider)
        if status not in third_gate.PASSED:
            failed_faces.append({"round": tables_written[0], "piece": piece.number, "k": k, "sign": sign,
                                 "quadratics": tuple(x.copy() for x in piece.quadratics)})
        return status, w

    real_write_tables = third_gate.write_tables

    def write_tables(*arguments):
        real_write_tables(*arguments)
        tables_written[0] += 1

    real_quadratics_on_part = third_gate.quadratics_on_part

    def quadratics_on_part(quadratics, piece_low, piece_high, part_low, part_high):
        if on_cut is not None:
            on_cut(tables_written[0], quadratics, piece_low, piece_high, part_low, part_high)
        return real_quadratics_on_part(quadratics, piece_low, piece_high, part_low, part_high)

    real_quadratics_of_half = third_gate.quadratics_of_half

    def quadratics_of_half(piece, samples, misses, held_back):
        result = real_quadratics_of_half(piece, samples, misses, held_back)
        if on_half is not None:
            on_half(tables_written[0], piece, samples, misses, held_back, result[0])
        return result

    simulations = SavedSimulations(points, misses, STARTING_SAMPLES, None)
    third_gate.quadratics_on_part = quadratics_on_part
    third_gate.quadratics_of_half = quadratics_of_half
    third_gate.FOLDER = REPLAY_FOLDER
    third_gate.START_FROM = START_FROM
    third_gate.EARLIER_FOLDERS = EARLIER_FOLDERS
    third_gate.MARGIN = MARGIN
    third_gate.MOST_ROUNDS = ROUNDS
    third_gate.starting_samples = starting_samples
    third_gate.face_test = face_test
    third_gate.write_tables = write_tables
    third_gate.fit_test.simulation_pool = lambda *arguments: contextlib.nullcontext()
    pr.misses = simulations
    started = time.perf_counter()
    third_gate.main(MECHANISM)
    problem = problem_holder["problem"]
    assert simulations.next == len(points), f"the replay used {simulations.next} of {len(points)} samples"
    print(f"replay: {time.perf_counter() - started:.0f} s, largest change of a point {simulations.largest_point_change}",
          flush=True)

    # The replay must find the failed faces of the run, in each round.
    run_faces = pd.read_csv(run / "faces.csv")
    replay_faces = pd.read_csv(out / REPLAY_FOLDER / problem.stem / "faces.csv")
    key = ["round", "piece", "parameter_row", "side", "result", "worst_measurement_row"]
    same = run_faces[key].reset_index(drop=True).equals(replay_faces[key].reset_index(drop=True))
    print(f"failed faces: run {len(run_faces)}, replay {len(replay_faces)}, the same: {same}", flush=True)
    assert same, "the replay does not find the failed faces of the run"
    return problem, run, failed_faces


def main():
    problem, run, failed_faces = replay_run()
    run_faces = pd.read_csv(run / "faces.csv")

    last = ROUNDS - 1
    last_faces = run_faces[run_faces["round"] == last]
    worst_counts = last_faces["worst_measurement_row"].value_counts()
    index = problem.measurements.index
    most_often = np.isin(index, worst_counts.index[:MOST_OFTEN_WORST])
    all_worst = np.isin(index, worst_counts.index)
    measurements = pd.read_csv(core.MEASUREMENTS)
    print(f"the {MOST_OFTEN_WORST} measurements that are most often the worst at a failed face of round {last}:")
    print(measurements.loc[index[most_often], ["source", "temperature_K", "pressure_Pa", "signal_target"]]
          .assign(failed_faces=worst_counts).to_string(), flush=True)

    faces, labels = [], []
    for face in (f for f in failed_faces if f["round"] == last):
        c, b, A, epsilon = face["quadratics"]
        ratio = epsilon / problem.u
        changes = [("full epsilon", len(ratio), epsilon),
                   (f"epsilon 0 for the {MOST_OFTEN_WORST} most often worst", int(most_often.sum()),
                    np.where(most_often, 0.0, epsilon)),
                   ("epsilon 0 for all worst", int(all_worst.sum()), np.where(all_worst, 0.0, epsilon))]
        changes += [(f"epsilon 0 above {t}", int(np.sum(ratio > t)), np.where(ratio > t, 0.0, epsilon))
                    for t in THRESHOLDS]
        changes += [(f"epsilon x {s}", len(ratio), s * epsilon) for s in SCALES]
        faces.append((c, b, A, face["k"], face["sign"], problem.u, changes))
        labels.append(face)
    started = time.perf_counter()
    with ProcessPoolExecutor(WORKERS) as pool:
        statuses = list(pool.map(face_statuses, faces))
    rows = []
    for face, (_, _, _, _, _, _, changes), status_list in zip(labels, faces, statuses):
        for (name, changed, _), status in zip(changes, status_list):
            rows.append({"piece": face["piece"], "parameter_row": problem.rows[face["k"]],
                         "side": "low" if face["sign"] < 0 else "high", "change": name,
                         "measurements_changed": changed, "status": status,
                         "passed": status in third_gate.PASSED})
    table = pd.DataFrame(rows)
    table.to_csv(run / "faces_with_smaller_epsilon.csv", index=False)
    print(f"{len(faces)} failed faces of round {last}, {len(table)} relaxations "
          f"({time.perf_counter() - started:.0f} s)")
    print(table.groupby("change", sort=False).agg(faces=("passed", "size"), passed=("passed", "sum"),
                                                  changed_median=("measurements_changed", "median")).to_string())


if __name__ == "__main__":
    sys.exit(main())
